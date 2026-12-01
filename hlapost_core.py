#!/usr/bin/env python3
"""Reference indexing, read scoring, and Bayesian HLA class I genotyping.

The common index uses representative coding sequences from IPD-IMGT/HLA
and population frequency priors, with decoy sequences for other HLA genes.
Genotype scoring marginalizes over the allelic expression fraction.
"""
import argparse
import gzip
import json
import os
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

REFERENCE_DIR = Path(os.environ.get(
    "HLAPOST_REFERENCE_DIR", Path(__file__).resolve().parent / "references"
))
CAND_FASTA = REFERENCE_DIR / "candidates_ABC.fasta"
IMGT_NUC = REFERENCE_DIR / "hla_nuc.fasta"
FREQ_TSV = REFERENCE_DIR / "hla_freq.tsv"
LOCI = ["A", "B", "C"]
DECOY_GENES = ["E", "F", "G", "H", "J", "K", "L", "N", "S", "T", "U", "V", "W", "Y"]

MIN_FREQ = 1e-4      # candidate set: max over the 5 populations
K = 12               # seed length
SEQ_ERR = 0.01       # per-base mismatch weight
EPS = 0.02           # noise-component weight
NOISE_MM = 3         # noise floor = density of a read with NOISE_MM mismatches
MM_FRAC = 0.06       # max mismatches per pair = ceil(MM_FRAC * pair length)
# Lower bound on the modeled expression fraction of the minor allele.
BETA_MIN = 0.2
BETA = np.round(np.arange(BETA_MIN, 1 - BETA_MIN + 1e-9, 0.05), 4)
BETA_W = (BETA * (1 - BETA)) ** 2                # Beta(3,3) shape
BETA_W = BETA_W / BETA_W.sum()
ENC = np.full(256, 4, dtype=np.uint8)
for i, c in enumerate(b"ACGT"):
    ENC[c] = i
    ENC[c + 32] = i
PAD = 5
EXCLUDED_PARTIAL = []


def two_field_sort_key(two):
    return (two[0], [int(x) for x in two.split("*")[1].split(":")])


def read_fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = line[1:].strip(), []
        else:
            seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def load_allele_frequencies():
    mean, mx = {}, {}
    with open(FREQ_TSV) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            v = [float(x) for x in f[1:6]]
            mean[f[0]], mx[f[0]] = sum(v) / 5, max(v)
    return mean, mx


def allele_sort_key(allele):
    return [int(x) if x.isdigit() else 0 for x in allele.split("*")[1].rstrip("NLSQCA").split(":")]


def build_common_allele_index(min_freq=MIN_FREQ):
    """Representative CDS per common 2-field allele = among its FULL-LENGTH members (>= 90% of the
    locus' typical CDS length), one with the most common length (ties -> longer, then lowest allele number). Taking the LONGEST member (v1)
    picked rare indel variants (e.g. C*03:03:01:32, +18bp). 2-field groups with no full-length member
    (e.g. B*55:07, 822bp) are excluded: per-read density 1/L
    would otherwise favour them."""
    mean, mx = load_allele_frequencies()
    groups = defaultdict(list)
    for h, s in read_fasta(IMGT_NUC):
        allele = h.split()[1]
        g = allele.split("*")[0]
        if g in LOCI and not allele.endswith("N"):
            two = ":".join(allele.split(":")[:2])
            if mx.get(two, 0) >= min_freq:
                groups[two].append((allele, s))
    locus_len = {l: Counter(len(s) for k, v in groups.items() if k[0] == l for _, s in v).most_common(1)[0][0] for l in LOCI}
    names, genes, seqs = [], [], []
    for two in sorted(groups, key=two_field_sort_key):
        members = [(a, q) for a, q in groups[two] if len(q) >= 0.9 * locus_len[two[0]]]   # full-length only
        if not members:
            EXCLUDED_PARTIAL.append(f"{two}({max(len(q) for _, q in groups[two])}bp)")
            continue
        ln = Counter(len(q) for _, q in members).most_common()
        top = max(c for _, c in ln)
        L = max(l for l, c in ln if c == top)
        allele, s = min(((a, s) for a, s in members if len(s) == L), key=lambda x: allele_sort_key(x[0]))
        names.append(two), genes.append(two[0]), seqs.append(s)
    best = {}
    for h, s in read_fasta(IMGT_NUC):
        allele = h.split()[1]
        g = allele.split("*")[0]
        if g in DECOY_GENES and not allele.endswith("N") and len(s) > len(best.get(g, ("", ""))[1]):
            best[g] = (allele, s)
    for g, (allele, s) in sorted(best.items()):
        names.append(allele), genes.append(g), seqs.append(s)
    L = max(map(len, seqs))
    ref = np.full((len(seqs), L + 2 * 200), PAD, dtype=np.uint8)   # 200bp pad each side
    for i, s in enumerate(seqs):
        ref[i, 200:200 + len(s)] = ENC[np.frombuffer(s.encode(), dtype=np.uint8)]
    index = defaultdict(list)
    for i, s in enumerate(seqs):
        for p in range(len(s) - K + 1):
            index[s[p:p + K]].append((i << 12) | (p + 200))
    index = {k: np.unique(np.array(v, dtype=np.int64)) for k, v in index.items()}
    prior = np.array([mean.get(n, 0.0) for n in names])
    return dict(names=names, genes=np.array(genes), lens=np.array([len(s) for s in seqs]),
                ref=ref, index=index, prior=prior)


def reverse_complement(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def score_mate_mismatches(seq, R):
    """min Hamming distance of one mate to every reference sequence (inf = no seed hit)."""
    n_ref = len(R["names"])
    best = np.full(n_ref, np.inf)
    for s in (seq, reverse_complement(seq)):
        diags = []
        for off in range(0, len(s) - K + 1, K):
            hits = R["index"].get(s[off:off + K])
            if hits is not None:
                diags.append(hits - off)
        if len(s) % K:                      # last seed flush with the read end
            off = len(s) - K
            hits = R["index"].get(s[off:off + K])
            if hits is not None:
                diags.append(hits - off)
        if not diags:
            continue
        d = np.unique(np.concatenate(diags))
        sid, start = d >> 12, d & 4095
        ok = (start >= 0) & (start + len(s) <= R["ref"].shape[1])
        sid, start = sid[ok], start[ok]
        r = ENC[np.frombuffer(s.encode(), dtype=np.uint8)]
        win = R["ref"][sid[:, None], start[:, None] + np.arange(len(s))[None, :]]
        mm = ((win != r[None, :]) & (win < 4) & (r[None, :] < 4)).sum(1)
        overlap = (win < 4).sum(1)
        mm = np.where(overlap >= min(len(s), 30), mm, np.inf).astype(float)
        np.minimum.at(best, sid, mm)
    return best


def read_fastq_sequences(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                yield line.strip()


def collect_common_allele_evidence(r1, r2, R):
    """Returns per-locus Counter of distance patterns (tuple over that locus' candidates)."""
    genes = R["genes"]
    gene_list = sorted(set(genes))
    gmask = {g: genes == g for g in gene_list}
    cache = {}
    patterns = {l: defaultdict(int) for l in LOCI}
    n_pairs = n_assigned = 0
    for s1, s2 in zip(read_fastq_sequences(r1), read_fastq_sequences(r2)):
        n_pairs += 1
        key = (s1, s2)
        if key in cache:
            res = cache[key]
        else:
            d1, d2 = score_mate_mismatches(s1, R), score_mate_mismatches(s2, R)
            h1, h2 = np.isfinite(d1).any(), np.isfinite(d2).any()
            if h1 and h2:
                d = d1 + d2
                plen = len(s1) + len(s2)
            elif h1 or h2:
                d = d1 if h1 else d2
                plen = len(s1) if h1 else len(s2)
            else:
                cache[key] = res = None
                continue
            max_mm = int(np.ceil(MM_FRAC * plen))
            gbest = {g: d[gmask[g]].min() for g in gene_list}
            overall = min(gbest.values())
            winners = [g for g in gene_list if gbest[g] == overall]
            if overall > max_mm or len(winners) != 1 or winners[0] not in LOCI:
                res = None
            else:
                g = winners[0]
                dl = d[gmask[g]]
                dl = np.where(dl <= max_mm, dl, -1).astype(np.int8)   # -1 = incompatible
                res = (g, dl.tobytes())
            cache[key] = res
        if res is not None:
            n_assigned += 1
            patterns[res[0]][res[1]] += 1
    return patterns, n_pairs, n_assigned


def infer_locus_genotype(locus, pats, R, use_prior=True):
    idx = np.where(R["genes"] == locus)[0]
    names = [R["names"][i] for i in idx]
    lens = R["lens"][idx].astype(float)
    n_a = len(idx)
    if not pats:
        return None
    keys = list(pats)
    counts = np.array([pats[k] for k in keys], dtype=float)
    D = np.stack([np.frombuffer(k, dtype=np.int8) for k in keys]).astype(float)  # (E, A)
    P = np.where(D >= 0, SEQ_ERR ** np.clip(D, 0, None), 0.0) / lens[None, :]      # (E, A)
    # noise density: as if a read with one mismatch more than the worst compatible one
    # noise = background: the read's mean density over ALL candidates of the locus (+ a tiny floor), i.e.
    # "some HLA allele other than the genotype" (contamination, mis-assigned paralog reads). A second allele
    # must explain clearly more than EPS of the reads to beat it.
    # The floor absorbs pairs with poor matches across all candidates, limiting the
    # influence of reads from paralogs, pseudogenes, or sequencing artifacts.
    u = (P.mean(1) + SEQ_ERR ** NOISE_MM / lens.mean())[:, None]
    prior = R["prior"][idx]
    prior = np.maximum(prior, prior[prior > 0].min() if (prior > 0).any() else 1e-6)
    prior = prior / prior.sum()
    lp = np.log(prior)

    # homozygous: P(r|a,a) = p_a
    hom_ll = (counts[:, None] * np.log((1 - EPS) * P + EPS * u)).sum(0)                # (A,)
    hom_post = hom_ll + (2 * lp if use_prior else 0)
    # heterozygous a<b, beta marginalised
    ia, ib = np.triu_indices(n_a, 1)
    het_prior = (np.log(2) + lp[ia] + lp[ib]) if use_prior else np.zeros(len(ia))
    # Upper bound (exact): log sum_beta w exp(ll_beta) <= max_beta ll_beta <= sum_r n log((1-eps) max(Pa,Pb) + eps u).
    # Pairs whose bound is > PRUNE nats below the best exact score have posterior < e^-PRUNE: skipped.
    PRUNE = 40.0
    chunk = 4000
    ub = np.empty(len(ia))
    for s in range(0, len(ia), chunk):
        a, b = ia[s:s + chunk], ib[s:s + chunk]
        ub[s:s + chunk] = counts @ np.log((1 - EPS) * np.maximum(P[:, a], P[:, b]) + EPS * u)
    ub += het_prior
    order = np.argsort(-ub)
    het_ll = np.full(len(ia), -np.inf)
    best = hom_post.max()
    logw = np.log(BETA_W)
    step = 256
    for s in range(0, len(order), step):
        sel = order[s:s + step]
        if ub[sel[0]] < best - PRUNE:
            break
        Pa, Pb = P[:, ia[sel]], P[:, ib[sel]]                                            # (E, C)
        ll_beta = np.stack([counts @ np.log((1 - EPS) * (bt * Pa + (1 - bt) * Pb) + EPS * u)
                            for bt in BETA])                                             # (nb, C)
        m = ll_beta.max(0)
        het_ll[sel] = m + np.log(np.exp(ll_beta - m + logw[:, None]).sum(0))
        best = max(best, (het_ll[sel] + het_prior[sel]).max())
    het_post = het_ll + het_prior
    all_post = np.concatenate([hom_post, het_post])
    all_gt = [(i, i) for i in range(n_a)] + list(zip(ia, ib))
    z = all_post.max()
    probs = np.exp(all_post - z)
    probs /= probs.sum()
    order = np.argsort(-probs)[:5]
    top = [dict(genotype=[names[all_gt[j][0]], names[all_gt[j][1]]], posterior=float(probs[j])) for j in order]
    # marginal posterior of each allele being present
    present = np.zeros(n_a)
    for j, (x, y) in enumerate(all_gt):
        present[x] += probs[j]
        if y != x:
            present[y] += probs[j]
    return dict(call=top[0]["genotype"], posterior=top[0]["posterior"], top=top,
                n_reads=int(counts.sum()), n_classes=len(keys),
                allele_presence={names[x]: float(present[x]) for x in np.argsort(-present)[:6]})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r1", required=True)
    ap.add_argument("--r2", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--no-prior", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    R = build_common_allele_index()
    t1 = time.time()
    pats, n_pairs, n_assigned = collect_common_allele_evidence(args.r1, args.r2, R)
    t2 = time.time()
    res = dict(n_pairs=n_pairs, n_assigned=n_assigned, n_candidates={l: int((R["genes"] == l).sum()) for l in LOCI},
               excluded_partial=EXCLUDED_PARTIAL)
    for l in LOCI:
        res[l] = infer_locus_genotype(l, pats[l], R, use_prior=not args.no_prior)
    t3 = time.time()
    res["timing_s"] = dict(reference=round(t1 - t0, 2), evidence=round(t2 - t1, 2), genotype=round(t3 - t2, 2))
    Path(args.out).write_text(json.dumps(res, indent=1))
    for l in LOCI:
        r = res[l]
        print(l, r and r["call"], r and round(r["posterior"], 3), r and r["n_reads"], file=sys.stderr)
    print("timing", res["timing_s"], f"pairs {n_pairs} assigned {n_assigned}", file=sys.stderr)


if __name__ == "__main__":
    main()
