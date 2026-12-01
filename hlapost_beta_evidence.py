"""Read evidence and rare allele expansion for expression-fraction inference."""
import os
from collections import Counter, defaultdict
from itertools import repeat

import numpy as np

import hlapost_beta_genotyping as genotyping
from hlapost import align_mate_with_positions, count_aligned_mismatches
from hlapost_core import read_fastq_sequences

MIN_SUPPORT = int(os.environ.get("HLAPOST_MIN_SUPPORT", 2))
RARE_FLOOR = float(os.environ.get("HLAPOST_RARE_FLOOR", 1e-6))
IMPUTE_PARTIAL = os.environ.get("HLAPOST_IMPUTE_PARTIAL", "0") == "1"


def collect_read_evidence(r1, r2, R):
    """Collect mismatch patterns and retain per-locus read alignments."""
    genes = R["genes"]
    gene_list = sorted(set(genes))
    gmask = {g: genes == g for g in gene_list}
    cache = {}
    patterns = {l: defaultdict(int) for l in genotyping.LOCI}
    reads = {l: {} for l in genotyping.LOCI}
    n_pairs = n_assigned = 0
    mate2 = repeat("") if r2 is None else read_fastq_sequences(r2)
    for s1, s2 in zip(read_fastq_sequences(r1), mate2):
        n_pairs += 1
        key = (s1, s2)
        if key in cache:
            res = cache[key]
        else:
            (d1, p1), (d2, p2) = align_mate_with_positions(s1, R), align_mate_with_positions(s2, R)
            h1, h2 = np.isfinite(d1).any(), np.isfinite(d2).any()
            if h1 and h2:
                d, plen, used = d1 + d2, len(s1) + len(s2), [(d1, p1), (d2, p2)]
            elif h1 or h2:
                d, plen, used = (d1, len(s1), [(d1, p1)]) if h1 else (d2, len(s2), [(d2, p2)])
            else:
                cache[key] = None
                continue
            max_mm = int(np.ceil(genotyping.MM_FRAC * plen))
            gbest = {g: d[gmask[g]].min() for g in gene_list}
            overall = min(gbest.values())
            winners = [g for g in gene_list if gbest[g] == overall]
            if overall > max_mm or len(winners) != 1 or winners[0] not in genotyping.LOCI:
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


def build_rare_allele_catalog(R):
    """All full-length rare 2-field alleles of A/B/C whose representative has the locus' modal CDS
    length, so they share coordinates with the common alleles."""
    mean, _ = genotyping.load_allele_frequencies()
    common = set(R["names"])
    modal = {l: Counter(R["lens"][R["genes"] == l].tolist()).most_common(1)[0][0] for l in genotyping.LOCI}
    groups = defaultdict(list)
    common_members = defaultdict(list)
    for h, s in genotyping.read_fasta(genotyping.IMGT_NUC):
        allele = h.split()[1]
        g = allele.split("*")[0]
        if g in genotyping.LOCI and not allele.endswith("N"):
            two = ":".join(allele.split(":")[:2])
            if two not in common:
                groups[two].append((allele, s))
            else:
                common_members[two].append((allele, s))
    rare = {l: dict(names=[], seqs=[], prior=[], reps=[]) for l in genotyping.LOCI}
    tmpl = {l: [genotyping.ENC[np.frombuffer(q.encode(), dtype=np.uint8)] for two, ss in common_members.items() if two[0] == l
                for _, q in ss[:1] if len(q) == modal[l]] for l in genotyping.LOCI}
    tmpl = {l: np.array(v) for l, v in tmpl.items()}
    for two, members in groups.items():
        l = two[0]
        full = [(a, q) for a, q in members if len(q) == modal[l]]
        if not full:
            # With HLAPOST_IMPUTE_PARTIAL=1, a 2-field allele known only from a partial CDS (typically
            # exons 2-3, 546bp) is completed with the closest common full-length allele outside the sequenced
            # segment (the same idea as OptiType's imputed reference), so it can be retrieved like any rare allele.
            if not IMPUTE_PARTIAL:
                continue
            allele, q = max(members, key=lambda x: (len(x[1]), [-v for v in genotyping.allele_sort_key(x[0])]))
            e = genotyping.ENC[np.frombuffer(q.encode(), dtype=np.uint8)]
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
        allele, s = min(full, key=lambda x: genotyping.allele_sort_key(x[0]))
        rare[l]["names"].append(two)
        rare[l]["seqs"].append(s)
        rare[l]["reps"].append(allele)
        rare[l]["prior"].append(max(mean.get(two, 0.0), RARE_FLOOR))
    width = R["ref"].shape[1]
    # all distinct full-length members of each COMMON 2-field allele (same coordinates), used in rank_rare_alleles()
    # so that a sample's own 3/4-field variant of a common allele is not credited to a rare allele
    rare["members"], rare["member_names"] = {}, {}
    for two, ss in common_members.items():
        first = {}
        for a, q in sorted(ss, key=lambda x: genotyping.allele_sort_key(x[0])):     # one name per distinct CDS: lowest-numbered member
            if len(q) == modal[two[0]]:
                first.setdefault(q, a)
        if first:
            qs = sorted(first)
            m = np.full((len(qs), width), genotyping.PAD, dtype=np.uint8)
            for i, q in enumerate(qs):
                m[i, 200:200 + len(q)] = genotyping.ENC[np.frombuffer(q.encode(), dtype=np.uint8)]
            rare["members"][two] = m
            rare["member_names"][two] = [first[q] for q in qs]
    for l in genotyping.LOCI:
        m = np.full((len(rare[l]["seqs"]), width), genotyping.PAD, dtype=np.uint8)
        for i, s in enumerate(rare[l]["seqs"]):
            m[i, 200:200 + len(s)] = genotyping.ENC[np.frombuffer(s.encode(), dtype=np.uint8)]
        rare[l]["ref"] = m
    return rare


def rank_rare_alleles(locus, reads, call, R, rare, top_k, max_pairs=3000, seed=0):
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
    cap = int(np.ceil(genotyping.MM_FRAC * 2 * max(len(k[0]) for k in keys))) + 1     # "incompatible" penalty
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
        tot = count_aligned_mismatches(M, aligned)
        # a/b mismatches = min over their known full-length members (own 3/4-field variants)
        for which, Mm in ((0, Ma), (1, Mb)):
            if Mm is None:
                continue
            tm = count_aligned_mismatches(Mm, aligned)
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


def extend_allele_index(R, rare, extra):
    """Append rare alleles {locus: [names]} to the allele index."""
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
            for p in range(len(s) - genotyping.K + 1):
                add[s[p:p + genotyping.K]].append((n << 12) | (p + 200))
            n += 1
    for k, v in add.items():
        v = np.array(v, dtype=np.int64)
        index[k] = np.unique(np.concatenate([index[k], v])) if k in index else np.unique(v)
    # keep loci contiguous is not required: infer_locus_genotype selects rows by gene label
    return dict(names=names, genes=np.array(genes), lens=np.array(lens), ref=np.vstack(rows),
                index=index, prior=np.array(prior), reps=reps)
