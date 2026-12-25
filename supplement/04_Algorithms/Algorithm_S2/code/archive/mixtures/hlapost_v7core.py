#!/usr/bin/env python3
"""hlapost v7 core (DEVELOPMENT) = v6 core + G-group-level decision (env HLAPOST_GLEVEL, default 1):
the genotype posterior is summed over genotypes whose two alleles fall in the same pair of IMGT G groups
(identical exons 2+3 = the resolution of the SBT truth typing and of OptiType), the MAP is taken over
G-group pairs and each group is reported by its lead 2-field name (C*07:01:01G -> C*07:01). The
allele-level MAP is kept as "call_allele". Developed on dev data only (val24/test24/testB/testC/testC37).
hlapost v6 core = v5 core + minimum minor-allele fraction BETA_MIN (env HLAPOST_BETA_MIN). Used by hlapost_v4.py when HLAPOST_BASE=hlapost_v6core.\nv2 header: Bayesian HLA class I genotyper for (sparse) RNA-seq reads.

Pipeline (see research/ALGORITHMS_EXPLAINED.md section 7):
  1. Reference = common 2-field alleles of A/B/C (max population frequency >= MIN_FREQ in arcasHLA's
     external hla_freq.tsv; one CDS per 2-field, from candidates_ABC.fasta) + one decoy CDS per other
     HLA class I gene (E, F, G, H, J, K, L, ...) to absorb paralog reads.
  2. Each mate: 12-mer seeds (both strands) -> diagonals -> ungapped Hamming distance to every hit
     allele. Pair distance to allele a = mm(mate1, a) + mm(mate2, a); a mate with no hit anywhere is
     ignored, a mate that hits other alleles but not a makes a incompatible.
  3. Locus assignment: a pair counts for locus X only if its best distance at X is strictly smaller
     than at every other gene (incl. decoys).
  4. Per locus, evidence classes = identical distance patterns over that locus' candidates.
     p_a(r) = (SEQ_ERR)^mm / L_a for mm <= max_mm (else 0); noise mixture eps * u.
  5. Genotype posterior: P(a,b | R) ∝ P(a,b) * sum_beta prior(beta) * prod_r P(r | a,b,beta)
     - beta (allelic expression fraction) is MARGINALISED over a Beta(3,3)-shaped grid, so the
       homozygous/heterozygous decision is an ordinary posterior comparison (no threshold).
     - P(a,b) = Hardy-Weinberg from ancestry-agnostic mean population frequency.
  Output: MAP genotype + posterior probability per locus, and the top alternatives.
"""
import argparse
import gzip
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

RESEARCH = Path("/data/lab/data/research")
CAND_FASTA = RESEARCH / "bulk_graph_benchmark" / "references" / "candidates_ABC.fasta"
IMGT_NUC = RESEARCH / "repos" / "arcashla" / "dat" / "IMGTHLA" / "hla_nuc.fasta"
FREQ_TSV = RESEARCH / "repos" / "arcashla" / "dat" / "info" / "hla_freq.tsv"
LOCI = ["A", "B", "C"]
DECOY_GENES = ["E", "F", "G", "H", "J", "K", "L", "N", "S", "T", "U", "V", "W", "Y"]

MIN_FREQ = 1e-4      # candidate set: max over the 5 populations
K = 12               # seed length
SEQ_ERR = 0.01       # per-base mismatch weight
EPS = 0.02           # noise-component weight
NOISE_MM = 3         # noise floor = density of a read with NOISE_MM mismatches (v5)
MM_FRAC = 0.06       # max mismatches per pair = ceil(MM_FRAC * pair length)
# v6: biological floor on the minor allele's expression fraction. Germline heterozygotes rarely show
# allelic imbalance beyond ~2:8; a "second allele" supported by only a few % of the reads at its
# distinguishing sites (contamination, paralogs, errors) must not be explained by beta = 0.05.
# Diagnostic: results/zygosity_diag/ (false hets: 0.3-16% at distinguishing sites; true hets 30-60%).
import os as _os  # noqa: E402
BETA_MIN = 0.2  # FROZEN v6 (chosen on dev2: 0.15 and 0.2 identical, 0.05 = v5)
BETA = np.round(np.arange(BETA_MIN, 1 - BETA_MIN + 1e-9, 0.05), 4)
BETA_W = (BETA * (1 - BETA)) ** 2                # Beta(3,3) shape
BETA_W = BETA_W / BETA_W.sum()
ENC = np.full(256, 4, dtype=np.uint8)
for i, c in enumerate(b"ACGT"):
    ENC[c] = i
    ENC[c + 32] = i
PAD = 5
EXCLUDED_PARTIAL = []
NOM_G = RESEARCH / "repos" / "arcashla" / "dat" / "IMGTHLA" / "wmda" / "hla_nom_g.txt"
GLEVEL = _os.environ.get("HLAPOST_GLEVEL", "1") == "1"
DUMP_N = int(_os.environ.get("HLAPOST_DUMP", "0"))       # >0: store top-N genotype likelihoods (cohort EM)
_G2 = None


def g_of(allele):
    """Full IMGT allele name (the candidate's representative sequence) -> (G group, lead 2-field name);
    an allele in no G group (unique exons 2+3) is its own group, named by its 2-field name."""
    global _G2
    if _G2 is None:
        _G2 = {}
        for line in open(NOM_G):
            if line.startswith("#"):
                continue
            loc, als, grp = line.strip().split(";")
            for a in als.split("/"):
                g = grp or ":".join(a.split(":")[:2])
                _G2[loc + a] = (loc + g, loc + ":".join(g.split(":")[:2]))
    two = ":".join(allele.split(":")[:2])
    return _G2.get(allele, (two, two))


def natkey_two(two):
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


def load_freq():
    mean, mx = {}, {}
    with open(FREQ_TSV) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            v = [float(x) for x in f[1:6]]
            mean[f[0]], mx[f[0]] = sum(v) / 5, max(v)
    return mean, mx


def natkey(allele):
    return [int(x) if x.isdigit() else 0 for x in allele.split("*")[1].rstrip("NLSQCA").split(":")]


def build_reference(min_freq=MIN_FREQ):
    """Representative CDS per common 2-field allele = among its FULL-LENGTH members (>= 90% of the
    locus' typical CDS length), one with the most common length (ties -> longer, then lowest allele number). Taking the LONGEST member (v1)
    picked rare indel variants (e.g. C*03:03:01:32, +18bp). 2-field groups with no full-length member
    (e.g. B*55:07, 822bp) are excluded: per-read density 1/L
    would otherwise favour them."""
    mean, mx = load_freq()
    groups = defaultdict(list)
    for h, s in read_fasta(IMGT_NUC):
        allele = h.split()[1]
        g = allele.split("*")[0]
        if g in LOCI and not allele.endswith("N"):
            two = ":".join(allele.split(":")[:2])
            if mx.get(two, 0) >= min_freq:
                groups[two].append((allele, s))
    locus_len = {l: Counter(len(s) for k, v in groups.items() if k[0] == l for _, s in v).most_common(1)[0][0] for l in LOCI}
    names, genes, seqs, reps = [], [], [], []
    for two in sorted(groups, key=natkey_two):
        members = [(a, q) for a, q in groups[two] if len(q) >= 0.9 * locus_len[two[0]]]   # full-length only
        if not members:
            EXCLUDED_PARTIAL.append(f"{two}({max(len(q) for _, q in groups[two])}bp)")
            continue
        ln = Counter(len(q) for _, q in members).most_common()
        top = max(c for _, c in ln)
        L = max(l for l, c in ln if c == top)
        allele, s = min(((a, s) for a, s in members if len(s) == L), key=lambda x: natkey(x[0]))
        names.append(two), genes.append(two[0]), seqs.append(s), reps.append(allele)
    best = {}
    for h, s in read_fasta(IMGT_NUC):
        allele = h.split()[1]
        g = allele.split("*")[0]
        if g in DECOY_GENES and not allele.endswith("N") and len(s) > len(best.get(g, ("", ""))[1]):
            best[g] = (allele, s)
    for g, (allele, s) in sorted(best.items()):
        names.append(allele), genes.append(g), seqs.append(s), reps.append(allele)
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
                ref=ref, index=index, prior=prior, reps=reps)


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def mate_distances(seq, R):
    """min Hamming distance of one mate to every reference sequence (inf = no seed hit)."""
    n_ref = len(R["names"])
    best = np.full(n_ref, np.inf)
    for s in (seq, revcomp(seq)):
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


def read_fastq_seqs(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                yield line.strip()


def collect_evidence(r1, r2, R):
    """Returns per-locus Counter of distance patterns (tuple over that locus' candidates)."""
    genes = R["genes"]
    gene_list = sorted(set(genes))
    gmask = {g: genes == g for g in gene_list}
    cache = {}
    patterns = {l: defaultdict(int) for l in LOCI}
    n_pairs = n_assigned = 0
    for s1, s2 in zip(read_fastq_seqs(r1), read_fastq_seqs(r2)):
        n_pairs += 1
        key = (s1, s2)
        if key in cache:
            res = cache[key]
        else:
            d1, d2 = mate_distances(s1, R), mate_distances(s2, R)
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


def genotype_locus(locus, pats, R, use_prior=True):
    idx = np.where(R["genes"] == locus)[0]
    names = [R["names"][i] for i in idx]
    gg = [g_of(R["reps"][i]) for i in idx]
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
    # v5: + a real floor u0 = SEQ_ERR^NOISE_MM / L: a pair that EVERY candidate explains with >= NOISE_MM
    # mismatches (paralog / pseudogene / artefact reads) is absorbed by the noise component and no longer
    # gives a 100x-per-mismatch preference between candidates (v2's floor SEQ_ERR^12 was effectively 0).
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
    call_allele, post_allele = top[0]["genotype"], top[0]["posterior"]
    gpost = defaultdict(float)
    for j, (x, y) in enumerate(all_gt):
        gpost[tuple(sorted((gg[x], gg[y])))] += probs[j]
    gbest = max(gpost, key=gpost.get)
    # marginal posterior of each allele being present
    present = np.zeros(n_a)
    for j, (x, y) in enumerate(all_gt):
        present[x] += probs[j]
        if y != x:
            present[y] += probs[j]
    dump = None
    if DUMP_N:
        # direction 2 (cohort EM): per-genotype log-likelihood WITHOUT the population prior, top DUMP_N
        # genotypes by posterior; the cohort-level allele frequencies are re-estimated from these offline.
        lik = np.concatenate([hom_ll, het_ll])
        keep = np.argsort(-probs)[:DUMP_N]
        dump = dict(alleles=names, g_lead={names[i]: gg[i][1] for i in range(n_a)},
                    gt=[[int(all_gt[j][0]), int(all_gt[j][1])] for j in keep], loglik=[float(lik[j]) for j in keep])
    if GLEVEL:
        call, post = [gbest[0][1], gbest[1][1]], gpost[gbest]
    else:
        call, post = call_allele, post_allele
    log_evidence = float(z + np.log(np.exp(all_post - z).sum()))     # log P(reads at locus) up to pruning; for EM of SEQ_ERR/EPS
    return dict(call=call, posterior=post, call_allele=call_allele, posterior_allele=post_allele, log_evidence=log_evidence, dump=dump,
                call_g=[gbest[0][0], gbest[1][0]], posterior_g=gpost[gbest], top=top,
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
    R = build_reference()
    t1 = time.time()
    pats, n_pairs, n_assigned = collect_evidence(args.r1, args.r2, R)
    t2 = time.time()
    res = dict(n_pairs=n_pairs, n_assigned=n_assigned, n_candidates={l: int((R["genes"] == l).sum()) for l in LOCI},
               excluded_partial=EXCLUDED_PARTIAL)
    for l in LOCI:
        res[l] = genotype_locus(l, pats[l], R, use_prior=not args.no_prior)
    t3 = time.time()
    res["timing_s"] = dict(reference=round(t1 - t0, 2), evidence=round(t2 - t1, 2), genotype=round(t3 - t2, 2))
    Path(args.out).write_text(json.dumps(res, indent=1))
    for l in LOCI:
        r = res[l]
        print(l, r and r["call"], r and round(r["posterior"], 3), r and r["n_reads"], file=sys.stderr)
    print("timing", res["timing_s"], f"pairs {n_pairs} assigned {n_assigned}", file=sys.stderr)


if __name__ == "__main__":
    main()
