#!/usr/bin/env python3
"""Estimate HLA allele-specific expression fractions from RNA-seq reads.

Condition on a supplied or inferred heterozygous allele pair and estimate
the posterior of the fraction attributable to the first allele.
"""
import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

import hlapost_beta_genotyping as genotyping
import hlapost_beta_evidence as evidence
from hlapost import count_aligned_mismatches

GRID = np.linspace(0.0025, 0.9975, 400)


def infer_expression_fraction(locus, pats, R, call):
    idx = np.where(R["genes"] == locus)[0]
    names = [R["names"][i] for i in idx]
    ia, ib = names.index(call[0]), names.index(call[1])
    keys = list(pats)
    counts = np.array([pats[k] for k in keys], dtype=float)
    D = np.stack([np.frombuffer(k, dtype=np.int8) for k in keys]).astype(float)
    lens = R["lens"][idx].astype(float)
    P = np.where(D >= 0, genotyping.SEQ_ERR ** np.clip(D, 0, None), 0.0) / lens[None, :]
    u = P.mean(1) + genotyping.SEQ_ERR ** genotyping.NOISE_MM / lens.mean()
    Pa, Pb = P[:, ia], P[:, ib]
    ll = np.array([counts @ np.log((1 - genotyping.EPS) * (bt * Pa + (1 - bt) * Pb) + genotyping.EPS * u) for bt in GRID])
    post = np.exp(ll - ll.max())
    post /= post.sum()
    cdf = np.cumsum(post)
    q = lambda p: float(GRID[min(np.searchsorted(cdf, p), len(GRID) - 1)])
    da, db = D[:, ia], D[:, ib]
    da = np.where(da < 0, 99, da)
    db = np.where(db < 0, 99, db)
    na, nb = counts[da < db].sum(), counts[db < da].sum()
    return dict(allele_a=call[0], allele_b=call[1], beta_mean=float(post @ GRID), beta_median=q(0.5),
                ci95=[q(0.025), q(0.975)], ci50=[q(0.25), q(0.75)],
                p_beta_below_0p2_or_above_0p8=float(post[(GRID < 0.2) | (GRID > 0.8)].sum()),
                informative_reads=int(na + nb), reads_prefer_a=int(na), reads_prefer_b=int(nb),
                naive_beta=float(na / (na + nb)) if na + nb else None, n_reads=int(counts.sum()))


def main():
    ap = argparse.ArgumentParser(prog="hlapost_beta", description=__doc__)
    ap.add_argument("--r1", required=True)
    input_mode = ap.add_mutually_exclusive_group(required=True)
    input_mode.add_argument("--r2", help="mate FASTQ for paired-end input")
    input_mode.add_argument("--single", action="store_true", help="single-end cDNA reads in --r1 (10x R2)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--rare-k", type=int, default=10)
    ap.add_argument("--genotype", help="known germline genotype, e.g. 'A*02:01,A*24:02;B*07:02,B*08:01;C*07:01,C*07:02'"
                    " (tumour-normal design: genotype from the normal sample, beta from the tumour). Alleles"
                    " missing from the reference are added from the rare/imputed catalogue.")
    a = ap.parse_args()
    # Infer the RNA genotype before estimating the expression fraction.
    R = genotyping.build_common_allele_index()
    pats, reads, n_pairs, n_assigned = evidence.collect_read_evidence(a.r1, a.r2, R)
    res1 = {l: genotyping.infer_locus_genotype(l, pats[l], R) for l in genotyping.LOCI}
    extra = {}
    rare = None
    if a.rare_k > 0:
        rare = evidence.build_rare_allele_catalog(R)
        for l in genotyping.LOCI:
            if res1[l] is not None:
                picked, _ = evidence.rank_rare_alleles(l, reads[l], res1[l]["call"], R, rare, a.rare_k)
                if picked:
                    extra[l] = [p[0] for p in picked]
    given = {}
    if a.genotype:
        for part in a.genotype.split(";"):
            x, y = [t.strip() for t in part.split(",")]
            given[x[0]] = [":".join(x.split(":")[:2]), ":".join(y.split(":")[:2])]
            for al in given[x[0]]:
                if al not in R["names"]:
                    rare = rare or evidence.build_rare_allele_catalog(R)
                    if al in rare[x[0]]["names"] and al not in extra.get(x[0], []):
                        extra.setdefault(x[0], []).append(al)
    R2, pats2 = R, dict(pats)
    if extra:
        R2 = evidence.extend_allele_index(R, rare, extra)
        for l, lst in extra.items():
            M = np.vstack([rare[l]["ref"][rare[l]["names"].index(nm)][None, :] for nm in lst])
            acc = defaultdict(int)
            for cnt, pat, aligns, max_mm in reads[l].values():
                dn = count_aligned_mismatches(M, aligns)
                acc[pat + np.where(dn <= max_mm, dn, -1).astype(np.int8).tobytes()] += cnt
            pats2[l] = acc
    out = dict(n_pairs=n_pairs, n_assigned=n_assigned)
    for l in genotyping.LOCI:
        g = genotyping.infer_locus_genotype(l, pats2[l], R2) if l in extra else res1[l]
        if g is None:
            out[l] = None
            continue
        ca = g.get("call_allele", g["call"])
        rec = dict(call=g["call"], call_allele=ca, posterior=g["posterior"], heterozygous=ca[0] != ca[1])
        pair = given.get(l, ca)
        if l in given:
            rec["genotype_given"] = pair
            missing = [x for x in pair if x not in R2["names"]]
            if missing:
                rec["beta_error"] = f"allele(s) not in reference: {missing}"
                out[l] = rec
                continue
        if pair[0] != pair[1]:
            rec["beta"] = infer_expression_fraction(l, pats2[l], R2, pair)
        out[l] = rec
        print(l, pair, rec.get("beta", {}).get("beta_median"), rec.get("beta", {}).get("ci95"), file=sys.stderr)
    Path(a.out).write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
