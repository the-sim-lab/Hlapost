#!/usr/bin/env python3
"""hlapost v7 (DEVELOPMENT) = frozen v6 driver on the v7 core; MIN_SUPPORT / RARE_FLOOR from env.
hlapost v4 = v2 + data-driven RARE-allele expansion ("full-catalog retrieval, small-set inference").

v2 only ever considers the ~330 common alleles, so a true allele outside that set (dev: C*06:06,
B*44:27) has recall 0. Scoring the full IMGT catalog instead brought back the "rare near-neighbour
wins" failure (scHLAcount, ec_decoder). v4 keeps the common core and adds rare alleles only when the
reads ask for them:

  pass 1  v2 evidence + posterior on common alleles -> MAP genotype (a, b) per locus
  retrieval: every full-length rare 2-field allele of the locus (same CDS coordinates as the locus'
          common alleles) is compared, ungapped, at each read pair's alignment position on (a, b);
          score = net mismatch gain of substituting it for a or b (see retrieve()). (A first try ranked
          by "residual reads explained better" only: noise reads gave random rare alleles support 3-5
          and hundreds of B*44 variants tied, so the true B*44:27 was not retrieved.)
  expansion: top-K rare alleles with positive net gain (>= MIN_SUPPORT pairs improved) join the set
  pass 2  v2 evidence + posterior on common + expanded set. Rare alleles keep their (small) population
          frequency as prior (floor RARE_FLOOR), so frequency is a prior, not a filter.
A locus without residual support is not expanded (adaptive). Everything else is identical to v2
(imported, not copied, so v2's frozen behaviour is unchanged).
"""
import argparse
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib, os  # noqa: E402
B = importlib.import_module("hlapost_v7core")  # v7 DEVELOPMENT base

MIN_SUPPORT = int(os.environ.get("HLAPOST_MIN_SUPPORT", 2))   # v6: 2
RARE_FLOOR = float(os.environ.get("HLAPOST_RARE_FLOOR", 1e-6))  # v6: 1e-6
IMPUTE_PARTIAL = os.environ.get("HLAPOST_IMPUTE_PARTIAL", "0") == "1"   # v6: no


def mate_dist_pos(seq, R):
    """B.mate_distances plus, per reference row, the (start, oriented encoded read) of its best hit."""
    n_ref = len(R["names"])
    best = np.full(n_ref, np.inf)
    pos = {}
    for s in (seq, B.revcomp(seq)):
        diags = []
        for off in range(0, len(s) - B.K + 1, B.K):
            hits = R["index"].get(s[off:off + B.K])
            if hits is not None:
                diags.append(hits - off)
        if len(s) % B.K:
            off = len(s) - B.K
            hits = R["index"].get(s[off:off + B.K])
            if hits is not None:
                diags.append(hits - off)
        if not diags:
            continue
        d = np.unique(np.concatenate(diags))
        sid, start = d >> 12, d & 4095
        ok = (start >= 0) & (start + len(s) <= R["ref"].shape[1])
        sid, start = sid[ok], start[ok]
        r = B.ENC[np.frombuffer(s.encode(), dtype=np.uint8)]
        win = R["ref"][sid[:, None], start[:, None] + np.arange(len(s))[None, :]]
        mm = ((win != r[None, :]) & (win < 4) & (r[None, :] < 4)).sum(1)
        overlap = (win < 4).sum(1)
        mm = np.where(overlap >= min(len(s), 30), mm, np.inf).astype(float)
        order = np.lexsort((mm, sid))                # per row, its smallest-mm hit first
        rows, first = np.unique(sid[order], return_index=True)
        for j, i in zip(rows.tolist(), order[first].tolist()):
            if mm[i] < best[j]:
                best[j] = mm[i]
                pos[j] = (int(start[i]), r)
    return best, pos


def collect_evidence_keep(r1, r2, R):
    """v2's collect_evidence, additionally returning each locus' distinct read pairs ->
    (count, pattern, aligns, max_mm); aligns = [(start, oriented read)] of the mates used, taken from
    the best-matching row of the assigned locus (None for a used mate with no hit in that locus)."""
    genes = R["genes"]
    gene_list = sorted(set(genes))
    gmask = {g: genes == g for g in gene_list}
    cache = {}
    patterns = {l: defaultdict(int) for l in B.LOCI}
    reads = {l: {} for l in B.LOCI}
    n_pairs = n_assigned = 0
    for s1, s2 in zip(B.read_fastq_seqs(r1), B.read_fastq_seqs(r2)):
        n_pairs += 1
        key = (s1, s2)
        if key in cache:
            res = cache[key]
        else:
            (d1, p1), (d2, p2) = mate_dist_pos(s1, R), mate_dist_pos(s2, R)
            h1, h2 = np.isfinite(d1).any(), np.isfinite(d2).any()
            if h1 and h2:
                d, plen, used = d1 + d2, len(s1) + len(s2), [(d1, p1), (d2, p2)]
            elif h1 or h2:
                d, plen, used = (d1, len(s1), [(d1, p1)]) if h1 else (d2, len(s2), [(d2, p2)])
            else:
                cache[key] = None
                continue
            max_mm = int(np.ceil(B.MM_FRAC * plen))
            gbest = {g: d[gmask[g]].min() for g in gene_list}
            overall = min(gbest.values())
            winners = [g for g in gene_list if gbest[g] == overall]
            if overall > max_mm or len(winners) != 1 or winners[0] not in B.LOCI:
                res = None
            else:
                g = winners[0]
                dl = np.where(d[gmask[g]] <= max_mm, d[gmask[g]], -1).astype(np.int8)
                rows = np.where(gmask[g])[0]
                aligns = []
                for dm, pm in used:
                    j = rows[int(np.argmin(dm[rows]))]
                    aligns.append(pm.get(int(j)) if np.isfinite(dm[j]) else None)
                res = (g, dl.tobytes(), aligns, max_mm)
            cache[key] = res
        if res is not None:
            n_assigned += 1
            patterns[res[0]][res[1]] += 1
            c = reads[res[0]].get(key)
            reads[res[0]][key] = (1 if c is None else c[0] + 1, res[1], res[2], res[3])
    return patterns, reads, n_pairs, n_assigned


def mm_at(M, aligns):
    """Summed ungapped mismatches of rows M at the stored mate alignments (inf if a used mate had none)."""
    tot = np.zeros(len(M))
    for al in aligns:
        if al is None:
            return np.full(len(M), np.inf)
        start, r = al
        win = M[:, start:start + len(r)]
        tot += ((win != r[None, :]) & (win < 4) & (r[None, :] < 4)).sum(1)
    return tot


def build_rare(R):
    """All full-length rare 2-field alleles of A/B/C whose representative has the locus' modal CDS
    length (so they share coordinates with the common alleles). Same representative rule as v2."""
    mean, _ = B.load_freq()
    common = set(R["names"])
    modal = {l: Counter(R["lens"][R["genes"] == l].tolist()).most_common(1)[0][0] for l in B.LOCI}
    groups = defaultdict(list)
    common_members = defaultdict(list)
    for h, s in B.read_fasta(B.IMGT_NUC):
        allele = h.split()[1]
        g = allele.split("*")[0]
        if g in B.LOCI and not allele.endswith("N"):
            two = ":".join(allele.split(":")[:2])
            if two not in common:
                groups[two].append((allele, s))
            else:
                common_members[two].append(s)
    rare = {l: dict(names=[], seqs=[], prior=[], reps=[]) for l in B.LOCI}
    tmpl = {l: [B.ENC[np.frombuffer(q.encode(), dtype=np.uint8)] for two, ss in common_members.items() if two[0] == l
                for q in ss[:1] if len(q) == modal[l]] for l in B.LOCI}
    tmpl = {l: np.array(v) for l, v in tmpl.items()}
    for two, members in groups.items():
        l = two[0]
        full = [(a, q) for a, q in members if len(q) == modal[l]]
        if not full:
            # v7 (env HLAPOST_IMPUTE_PARTIAL=1): a 2-field allele known only from a partial CDS (typically
            # exons 2-3, 546bp) is completed with the closest common full-length allele outside the sequenced
            # segment (the same idea as OptiType's imputed reference), so it can be retrieved like any rare allele.
            if not IMPUTE_PARTIAL:
                continue
            allele, q = max(members, key=lambda x: (len(x[1]), [-v for v in B.natkey(x[0])]))
            e = B.ENC[np.frombuffer(q.encode(), dtype=np.uint8)]
            best = None
            for off in (73, 0):
                if off + len(e) > modal[l]:
                    continue
                mm = (tmpl[l][:, off:off + len(e)] != e[None, :]).sum(1)
                j = int(np.argmin(mm))
                if best is None or mm[j] < best[0]:
                    best = (int(mm[j]), off, j)
            if best is None or best[0] > 0.05 * len(e):
                continue
            mmn, off, j = best
            t = tmpl[l][j].copy()
            t[off:off + len(e)] = e
            s = "".join("ACGTN"[v] for v in t)
            rare[l]["names"].append(two)
            rare[l]["seqs"].append(s)
            rare[l]["reps"].append(allele)
            rare[l]["prior"].append(max(mean.get(two, 0.0), RARE_FLOOR))
            continue
        allele, s = min(full, key=lambda x: B.natkey(x[0]))
        rare[l]["names"].append(two)
        rare[l]["seqs"].append(s)
        rare[l]["reps"].append(allele)
        rare[l]["prior"].append(max(mean.get(two, 0.0), RARE_FLOOR))
    width = R["ref"].shape[1]
    # all distinct full-length members of each COMMON 2-field allele (same coordinates), used in retrieve()
    # so that a sample's own 3/4-field variant of a common allele is not credited to a rare allele
    rare["members"] = {}
    for two, ss in common_members.items():
        ss = sorted({q for q in ss if len(q) == modal[two[0]]})
        if ss:
            m = np.full((len(ss), width), B.PAD, dtype=np.uint8)
            for i, q in enumerate(ss):
                m[i, 200:200 + len(q)] = B.ENC[np.frombuffer(q.encode(), dtype=np.uint8)]
            rare["members"][two] = m
    for l in B.LOCI:
        m = np.full((len(rare[l]["seqs"]), width), B.PAD, dtype=np.uint8)
        for i, s in enumerate(rare[l]["seqs"]):
            m[i, 200:200 + len(s)] = B.ENC[np.frombuffer(s.encode(), dtype=np.uint8)]
        rare[l]["ref"] = m
    return rare


def retrieve(locus, reads, call, R, rare, top_k, max_pairs=3000, seed=0):
    """Rank the locus' rare alleles by NET gain of substituting them for one allele of the MAP genotype.

    On up to `max_pairs` distinct read pairs of the locus (count-weighted sample), with mismatch counts
    mm_a, mm_b (from pass 1) and mm_c (ungapped, at the pair's alignment position on a/b):
        gain(c replaces a) = sum_r n_r * (min(mm_a, mm_b) - min(mm_c, mm_b))   (likewise for b)
    i.e. reads c explains better MINUS reads it explains worse, in mismatch units. Random rare alleles
    that fit a few noise reads but break the rest score negative. Kept: gain > 0 and at least
    MIN_SUPPORT distinct pairs strictly improved; top_k by gain."""
    idx = np.where(R["genes"] == locus)[0]
    names = [R["names"][i] for i in idx]
    ia, ib = names.index(call[0]), names.index(call[1])
    M = rare[locus]["ref"]
    Ma, Mb = rare["members"].get(call[0]), rare["members"].get(call[1])
    if not len(M) or not reads:
        return [], 0
    keys = list(reads)
    w = np.array([reads[k][0] for k in keys], dtype=float)
    if len(keys) > max_pairs:
        rng = np.random.default_rng(seed)
        pick = rng.choice(len(keys), size=max_pairs, replace=False, p=w / w.sum())
        keys = [keys[i] for i in pick]
        w = np.ones(len(keys)) * (w.sum() / max_pairs)
    cap = int(np.ceil(B.MM_FRAC * 2 * max(len(k[0]) for k in keys))) + 1     # "incompatible" penalty
    gain_a = np.zeros(len(M))
    gain_b = np.zeros(len(M))
    better = np.zeros(len(M), dtype=int)
    for wk, (s1, s2) in zip(w, keys):
        d = np.frombuffer(reads[(s1, s2)][1], dtype=np.int8).astype(int)
        ma = d[ia] if d[ia] >= 0 else cap
        mb = d[ib] if d[ib] >= 0 else cap
        aligned = [al for al in reads[(s1, s2)][2] if al is not None]
        if not aligned or len(aligned) < len(reads[(s1, s2)][2]):
            continue
        tot = mm_at(M, aligned)
        # a/b mismatches = min over their known full-length members (own 3/4-field variants)
        for which, Mm in ((0, Ma), (1, Mb)):
            if Mm is None:
                continue
            tm = mm_at(Mm, aligned)
            if which == 0:
                ma = min(ma, int(tm.min()))
            else:
                mb = min(mb, int(tm.min()))
        mc = np.minimum(tot, cap)
        old = min(ma, mb)
        gain_a += wk * (old - np.minimum(mc, mb))
        gain_b += wk * (old - np.minimum(ma, mc))
        better += (mc < old).astype(int)
    gain = np.maximum(gain_a, gain_b)
    order = np.argsort(-gain)
    picked = [int(i) for i in order[:top_k] if gain[i] > 0 and better[i] >= MIN_SUPPORT]
    return [(rare[locus]["names"][i], round(float(gain[i]), 1)) for i in picked], len(keys)


def extend_reference(R, rare, extra):
    """Append rare alleles {locus: [names]} to the v2 reference (rows, k-mer index, prior)."""
    names, genes = list(R["names"]), list(R["genes"])
    lens, prior, reps = list(R["lens"]), list(R["prior"]), list(R["reps"])
    rows = [R["ref"]]
    index = dict(R["index"])
    add = defaultdict(list)
    n = len(names)
    for l, lst in extra.items():
        for nm in lst:
            i = rare[l]["names"].index(nm)
            s = rare[l]["seqs"][i]
            names.append(nm), genes.append(l), lens.append(len(s)), prior.append(rare[l]["prior"][i])
            reps.append(rare[l]["reps"][i])
            rows.append(rare[l]["ref"][i:i + 1])
            for p in range(len(s) - B.K + 1):
                add[s[p:p + B.K]].append((n << 12) | (p + 200))
            n += 1
    for k, v in add.items():
        v = np.array(v, dtype=np.int64)
        index[k] = np.unique(np.concatenate([index[k], v])) if k in index else np.unique(v)
    # keep loci contiguous is not required: genotype_locus selects rows by gene label
    return dict(names=names, genes=np.array(genes), lens=np.array(lens), ref=np.vstack(rows),
                index=index, prior=np.array(prior), reps=reps)


LEARN = os.environ.get("HLAPOST_LEARN", "0") == "1"      # v8 dev: per-sample EB estimate of (e, EPS)
LEARN_E = [0.0005, 0.001, 0.002, 0.004, 0.008, 0.015, 0.03]
LEARN_EPS = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2]


def learn_error_noise(pats, R, read_len):
    """Type-II ML over (e, EPS): maximise sum_l log P(reads_l | e, EPS) with genotypes summed out (pass-1,
    common alleles). e = per-base discrepancy rate; the genotyper's per-mismatch weight is e / (3 (1 - e)) and
    the normalised read likelihood adds len * log(1 - e). Coordinate ascent: e at EPS 0.05, EPS at that e,
    then e again. Sets B.SEQ_ERR and B.EPS; returns the chosen values."""
    nreads = {l: sum(pats[l].values()) for l in B.LOCI}
    cache = {}

    def score(e, eps):
        if (e, eps) not in cache:
            B.SEQ_ERR, B.EPS = e / (3 * (1 - e)), eps
            tot = 0.0
            for l in B.LOCI:
                g = B.genotype_locus(l, pats[l], R)
                if g:
                    tot += g["log_evidence"] + nreads[l] * read_len * np.log(1 - e)
            cache[(e, eps)] = tot
        return cache[(e, eps)]
    eps = 0.05
    e = max(LEARN_E, key=lambda x: score(x, eps))
    eps = max(LEARN_EPS, key=lambda x: score(e, x))
    e = max(LEARN_E, key=lambda x: score(x, eps))
    B.SEQ_ERR, B.EPS = e / (3 * (1 - e)), eps
    return dict(e=e, eps=eps, seq_err=B.SEQ_ERR, evaluated=len(cache))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r1", required=True)
    ap.add_argument("--r2", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--rare-k", type=int, default=10, help="max rare alleles added per locus (frozen v6: 10)")
    args = ap.parse_args()
    t0 = time.time()
    R = B.build_reference()
    pats, reads, n_pairs, n_assigned = collect_evidence_keep(args.r1, args.r2, R)
    learned = None
    if LEARN:
        rl = sum(len(x) for x in next(iter(r for l in B.LOCI for r in reads[l]), ("", "")))
        learned = learn_error_noise(pats, R, rl)
    res1 = {l: B.genotype_locus(l, pats[l], R) for l in B.LOCI}
    t1 = time.time()
    extra, info = {}, {}
    if args.rare_k > 0:
        rare = build_rare(R)
        for l in B.LOCI:
            if res1[l] is None:
                continue
            picked, n_resid = retrieve(l, reads[l], res1[l]["call"], R, rare, args.rare_k)
            info[l] = dict(scored_pairs=n_resid, added=picked)
            if picked:
                extra[l] = [p[0] for p in picked]
    t2 = time.time()
    if extra:
        R2 = extend_reference(R, rare, extra)
        # pass-2 evidence from pass-1 alignments: append the new rare columns to each stored pattern
        # (locus assignment kept from pass 1; no second pass over the FASTQ)
        pats2 = {}
        for l, lst in extra.items():
            M = np.vstack([rare[l]["ref"][rare[l]["names"].index(nm)][None, :] for nm in lst])
            acc = defaultdict(int)
            for cnt, pat, aligns, max_mm in reads[l].values():
                dn = mm_at(M, aligns)
                dn = np.where(dn <= max_mm, dn, -1).astype(np.int8)
                acc[pat + dn.tobytes()] += cnt
            pats2[l] = acc
        res = {l: (B.genotype_locus(l, pats2[l], R2) if l in extra else res1[l]) for l in B.LOCI}
    else:
        res = res1
    t3 = time.time()
    out = dict(n_pairs=n_pairs, n_assigned=n_assigned, rare_k=args.rare_k, expansion=info, learned=learned,
               pass1_call={l: res1[l] and res1[l]["call"] for l in B.LOCI},
               timing_s=dict(pass1=round(t1 - t0, 2), retrieval=round(t2 - t1, 2), pass2=round(t3 - t2, 2)))
    for l in B.LOCI:
        out[l] = res[l]
    Path(args.out).write_text(json.dumps(out, indent=1))
    for l in B.LOCI:
        r = res[l]
        print(l, r and r["call"], r and round(r["posterior"], 3), "pass1", out["pass1_call"][l],
              "added", info.get(l, {}).get("added"), file=sys.stderr)
    print("timing", out["timing_s"], file=sys.stderr)


if __name__ == "__main__":
    main()
