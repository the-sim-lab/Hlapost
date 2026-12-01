"""Reference indexing and G-group genotype scoring for expression-fraction inference."""
import os
from collections import Counter, defaultdict

import numpy as np

from hlapost_core import (
    DECOY_GENES, ENC, EPS, IMGT_NUC, K, LOCI, MIN_FREQ, MM_FRAC,
    NOISE_MM, PAD, REFERENCE_DIR, SEQ_ERR, allele_sort_key, load_allele_frequencies,
    read_fasta, two_field_sort_key,
)

# Genotype scoring marginalizes over this grid. Expression-fraction inference
# uses its own grid after selecting the allele pair.
BETA_MIN = 0.2
BETA = np.round(np.arange(BETA_MIN, 1 - BETA_MIN + 1e-9, 0.05), 4)
BETA_W = (BETA * (1 - BETA)) ** 2                # Beta(3,3) shape
BETA_W = BETA_W / BETA_W.sum()
EXCLUDED_PARTIAL = []
NOM_G = REFERENCE_DIR / "hla_nom_g.txt"
GLEVEL = os.environ.get("HLAPOST_GLEVEL", "1") == "1"
DUMP_N = int(os.environ.get("HLAPOST_DUMP", "0"))       # >0: store top-N genotype likelihoods (cohort EM)
_G2 = None


def allele_g_group(allele):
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


def build_common_allele_index(min_freq=MIN_FREQ):
    """Representative CDS per common 2-field allele = among its FULL-LENGTH members (>= 90% of the
    locus' typical CDS length), one with the most common length (ties -> longer, then lowest allele number). Taking the longest member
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
    names, genes, seqs, reps = [], [], [], []
    for two in sorted(groups, key=two_field_sort_key):
        members = [(a, q) for a, q in groups[two] if len(q) >= 0.9 * locus_len[two[0]]]   # full-length only
        if not members:
            EXCLUDED_PARTIAL.append(f"{two}({max(len(q) for _, q in groups[two])}bp)")
            continue
        ln = Counter(len(q) for _, q in members).most_common()
        top = max(c for _, c in ln)
        L = max(l for l, c in ln if c == top)
        allele, s = min(((a, s) for a, s in members if len(s) == L), key=lambda x: allele_sort_key(x[0]))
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


def infer_locus_genotype(locus, pats, R, use_prior=True):
    idx = np.where(R["genes"] == locus)[0]
    names = [R["names"][i] for i in idx]
    gg = [allele_g_group(R["reps"][i]) for i in idx]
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
