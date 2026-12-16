#!/usr/bin/env python3
"""
simulate_admixed_cohort.py - simulate an admixed, partly related cohort with a trait
whose causal effects may differ by local-ancestry background, global stratum or both.

The simulated cohort is written in EXACTLY the files the GWAS pipeline consumes:

    <out>.vcf.gz                    phased genotypes (gzip; one chromosome)
    <out>.msp.tsv                   true local ancestry, RFMix v2 .msp.tsv layout
    <out>.hapcount.<anc>.tsv.gz     Tractor haplotype counts  (same as extract_tractor_tracts.py)
    <out>.ancdose.<anc>.tsv.gz      Tractor ancestry-specific ALT dosages
    <out>.phenotypes.tsv            FID IID <trait> [<trait>_time <trait>_status] covariates stratum Q_<anc>
    <out>.kinship.tsv               pedigree kinship, sparse triplets (ID1 ID2 kinship), pairs > 0
    <out>.pedigree.tsv              IID FID father mother family_type sampled
    <out>.global_ancestry.tsv       IID stratum Q_<anc> (realized, genetic-length weighted)
    <out>.truth.tsv                 causal variants: per-ancestry betas, per-ancestry frequencies
    <out>.sim_params.json           every parameter used, plus the seed

Generative model
----------------
Variants: M biallelic SNPs on one chromosome arm (--region-mb, --cm-per-mb map), plus optionally
--n-null-variants SNPs on an UNLINKED chromosome (--null-chrom) that never carry causal effects, so
type-I error can be measured free of admixture LD with the causal region. Ancestral
MAF ~ U(maf_min, maf_max); ancestry-specific frequencies by Balding-Nichols with F_ST per
ancestry (--fst). Variants are unlinked within ancestry; admixture LD arises naturally.

Founders: each individual draws global proportions q ~ Dirichlet(conc * mean_q[stratum]).
Each founder haplotype is a Markov chain along the genetic map: ancestry switches at rate
--generations per Morgan, new state ~ q. Alleles ~ Bernoulli(p[anc, m]).

Relatedness: a fraction (--related-fraction) of each stratum's sampled individuals belong to
families built by meiosis (Poisson crossovers at 1/Morgan, ancestry labels inherited with the
haplotype, so the MSP is exact). Family types: sibpair (2 sibs sampled), trio (both parents
and child sampled), cousin (two first cousins sampled), halfsib (2 half-sibs sampled).
Pedigree kinship is computed recursively and written for sampled individuals.

Trait: liability
    L = sum_j sum_a beta[j,a] * AncDose[a, j]           causal, ancestry-specific effects
      + la_effect * sum_j (LA_het_anc[j] - mean)        direct local-ancestry effect (optional)
      + gamma * Q_<confound_anc>                         population-stratification confounding
      + stratum_offset[stratum]                          (optional) stratum-level environment
      + u (polygenic, u ~ pedigree: founders N(0, s2_u), child = mid-parent + N(0, s2_u/2))
      + 0.02*age + 0.1*sex + eps, eps ~ N(0,1)
  binary:        logit P(Y=1) = alpha + L, alpha chosen so mean prevalence = --prevalence
  quantitative:  Y = L
  survival:      Weibull(shape --weibull-shape) with hazard ratio exp(L); administrative
                 censoring tuned so the censored fraction = --censoring

Heterogeneity of causal effects (--het-model, --het in [0,1], --het-anc):
  homogeneous   beta[j,a] = b_j
  scaled        beta[j,a] = b_j * (1 + het * z[j,a]),  z ~ N(0,1)    (LA-specific noise)
  anc_specific  beta[j,het_anc] = b_j ; others = b_j*(1-het)         (het=1: only on that background)
  sign_flip     beta[j,het_anc] = b_j*(1-2*het) ; others = b_j      (het=1: opposite sign)
  strata        beta homogeneous across LA, but multiplied by (1 + het*s[stratum]), s = -1..1
                (effect modification by global stratum / environment, not by local ancestry)

All randomness flows from --seed, so a scenario is exactly reproducible.
"""
import argparse
import gzip
import json
import os
import sys

import numpy as np


# --------------------------------------------------------------------------------------
# Argument parsing
# --------------------------------------------------------------------------------------
def parse_strata(spec, n_anc):
    """'EUR:300:0.95,0.02,0.03;LAT1:400:0.45,0.08,0.47' -> [(name, n, mean_q)]"""
    out = []
    for part in spec.split(";"):
        part = part.strip()
        if not part:
            continue
        name, n, q = part.split(":")
        q = np.array([float(x) for x in q.split(",")], dtype=float)
        if len(q) != n_anc:
            sys.exit(f"stratum {name}: expected {n_anc} ancestry proportions, got {len(q)}")
        q = q / q.sum()
        out.append((name, int(n), q))
    return out


def get_parser(add_help=True, require_out=True):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
                                add_help=add_help)
    p.add_argument("--out", required=require_out, help="output prefix")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--ancestries", default="EUR,AFR,AMR", help="ancestry labels (order defines q vectors)")
    p.add_argument("--strata",
                   default="EUR:300:0.96,0.02,0.02;AAC:150:0.20,0.78,0.02;LAT1:400:0.45,0.08,0.47;LAT2:300:0.65,0.05,0.30",
                   help="name:N:q1,q2,...;name:N:q...  mean global ancestry per stratum")
    p.add_argument("--admix-concentration", type=float, default=25.0,
                   help="Dirichlet concentration around the stratum mean (higher = tighter)")
    p.add_argument("--generations", type=float, default=12.0, help="generations since admixture (tract length)")
    p.add_argument("--n-variants", type=int, default=4000)
    p.add_argument("--chrom", default="1")
    p.add_argument("--region-mb", type=float, default=20.0)
    p.add_argument("--region-start", type=int, default=10_000_000)
    p.add_argument("--cm-per-mb", type=float, default=1.0)
    p.add_argument("--n-null-variants", type=int, default=0,
                   help="variants on an UNLINKED second chromosome carrying no causal effects (type-I error set)")
    p.add_argument("--null-chrom", default="2")
    p.add_argument("--null-region-mb", type=float, default=20.0)
    p.add_argument("--fst", default="0.12,0.16,0.14", help="Balding-Nichols F_ST per ancestry (or one value)")
    p.add_argument("--maf-range", default="0.02,0.5")
    # relatedness
    p.add_argument("--related-fraction", type=float, default=0.0,
                   help="fraction of sampled individuals per stratum that belong to families")
    p.add_argument("--family-types", default="sibpair,trio,cousin",
                   help="comma list drawn uniformly: sibpair,trio,cousin,halfsib")
    # trait
    p.add_argument("--trait-name", default="TRAIT")
    p.add_argument("--trait-type", choices=["binary", "quantitative", "survival"], default="binary")
    p.add_argument("--prevalence", type=float, default=0.30)
    p.add_argument("--censoring", type=float, default=0.40, help="target censored fraction (survival)")
    p.add_argument("--weibull-shape", type=float, default=1.3)
    p.add_argument("--n-causal", type=int, default=10)
    p.add_argument("--effect", type=float, default=0.35, help="|beta| per causal variant (logOR / SD / logHR)")
    p.add_argument("--causal-maf-min", type=float, default=0.05,
                   help="causal variants drawn among variants with pooled MAF >= this")
    p.add_argument("--het-model", choices=["homogeneous", "scaled", "anc_specific", "sign_flip", "strata"],
                   default="homogeneous")
    p.add_argument("--het", type=float, default=0.0, help="heterogeneity strength in [0,1]")
    p.add_argument("--het-anc", default=None, help="ancestry carrying the distinct effect (default: last)")
    p.add_argument("--la-effect", type=float, default=0.0, help="direct effect of local ancestry at causal loci")
    p.add_argument("--confounding", type=float, default=0.0, help="gamma on Q_<confound-anc>")
    p.add_argument("--confound-anc", default=None, help="default: last ancestry")
    p.add_argument("--stratum-offsets", default=None,
                   help="name=value,... additive liability offsets per stratum (environment)")
    p.add_argument("--h2-bg", type=float, default=0.25,
                   help="polygenic background variance as fraction of non-causal variance")
    p.add_argument("--no-vcf", action="store_true", help="skip writing the phased VCF / MSP")
    p.add_argument("--no-tractor", action="store_true", help="skip writing hapcount/ancdose files")
    p.add_argument("--quiet", action="store_true")
    return p


# --------------------------------------------------------------------------------------
# Genetics
# --------------------------------------------------------------------------------------
class Cohort:
    """Container for everything simulated. Haplotype arrays are (2N, M) int8."""

    def __init__(self):
        self.ids = []            # sampled IDs, in output order
        self.stratum = []        # stratum per sampled individual
        self.H = None            # alleles  (2N, M)
        self.A = None            # ancestry (2N, M)
        self.ped = []            # (iid, fid, father, mother, family_type, sampled)
        self.q_design = None     # (N, k) Dirichlet draw used to simulate founders
        self.u = None            # polygenic value per sampled individual


def balding_nichols(rng, ancestral_p, fst):
    """ancestry-specific allele frequencies, one row per ancestry."""
    k = len(fst)
    P = np.empty((k, len(ancestral_p)))
    for a in range(k):
        F = fst[a]
        if F <= 0:
            P[a] = ancestral_p
            continue
        shape1 = ancestral_p * (1 - F) / F
        shape2 = (1 - ancestral_p) * (1 - F) / F
        P[a] = rng.beta(shape1, shape2)
    return np.clip(P, 0.001, 0.999)


def founder_haplotypes_batch(rng, Q, cm, generations):
    """Q: (n_ind, k). Returns ancestry array (2*n_ind, M) with individual i -> rows 2i, 2i+1."""
    n, k = Q.shape
    M = len(cm)
    A = np.empty((2 * n, M), dtype=np.int8)
    Q2 = np.repeat(Q, 2, axis=0)
    cum = np.cumsum(Q2, axis=1)
    def draw(rows):
        u = rng.random(len(rows))
        return (u[:, None] > cum[rows]).sum(axis=1).astype(np.int8)
    all_rows = np.arange(2 * n)
    state = draw(all_rows)
    A[:, 0] = state
    d_morgan = np.diff(cm) / 100.0
    p_switch = 1.0 - np.exp(-generations * d_morgan)
    for m in range(1, M):
        sw = rng.random(2 * n) < p_switch[m - 1]
        if sw.any():
            rows = all_rows[sw]
            state = state.copy()
            state[rows] = draw(rows)
        A[:, m] = state
    return np.clip(A, 0, k - 1)


def draw_alleles(rng, A, P):
    """A: (n_hap, M) ancestry codes; P: (k, M) freqs -> alleles (n_hap, M) int8."""
    pm = P[A, np.arange(A.shape[1])[None, :]]
    return (rng.random(A.shape) < pm).astype(np.int8)


def meiosis(rng, h0, h1, a0, a1, cm):
    """One gamete from a parent's two haplotypes (alleles h0/h1, ancestry a0/a1)."""
    L = (cm[-1] - cm[0]) / 100.0
    n_x = rng.poisson(L)
    cur = rng.integers(2)
    if n_x == 0:
        return (h0, a0) if cur == 0 else (h1, a1)
    xpos = np.sort(rng.uniform(cm[0], cm[-1], size=n_x))
    seg = np.searchsorted(xpos, cm, side="right")          # segment index per variant
    use1 = ((seg + cur) % 2).astype(bool)
    h = np.where(use1, h1, h0).astype(np.int8)
    a = np.where(use1, a1, a0).astype(np.int8)
    return h, a


# --------------------------------------------------------------------------------------
# Pedigree kinship
# --------------------------------------------------------------------------------------
def pedigree_kinship(ped):
    """ped: list of (iid, father, mother) in an order where parents precede children.
    Returns (ids, kinship matrix). Standard recursive algorithm."""
    ids = [p[0] for p in ped]
    idx = {iid: i for i, iid in enumerate(ids)}
    n = len(ids)
    K = np.zeros((n, n))
    for i, (iid, f, m) in enumerate(ped):
        fi = idx.get(f) if f else None
        mi = idx.get(m) if m else None
        if fi is None and mi is None:
            K[i, i] = 0.5
        else:
            K[i, i] = 0.5 * (1 + (K[fi, mi] if (fi is not None and mi is not None) else 0.0))
        for j in range(i):
            kf = K[j, fi] if fi is not None else 0.0
            km = K[j, mi] if mi is not None else 0.0
            K[i, j] = K[j, i] = 0.5 * (kf + km)
    return ids, K


# --------------------------------------------------------------------------------------
# Families
# --------------------------------------------------------------------------------------
FAMILY_SAMPLED = {"sibpair": 2, "trio": 3, "cousin": 2, "halfsib": 2}


def build_stratum(rng, name, n, mean_q, args, cm, P, counter):
    """Simulate one stratum. Returns dict with ids, H, A, Q, ped rows, u (polygenic)."""
    k = len(mean_q)
    n_rel = int(round(args.related_fraction * n))
    fam_types = [t for t in args.family_types.split(",") if t]
    for t in fam_types:
        if t not in FAMILY_SAMPLED:
            sys.exit(f"unknown family type {t}")

    # plan families until n_rel sampled individuals are covered
    families = []
    covered = 0
    while covered < n_rel and fam_types:
        t = fam_types[rng.integers(len(fam_types))]
        if covered + FAMILY_SAMPLED[t] > n_rel and covered > 0:
            break
        families.append(t)
        covered += FAMILY_SAMPLED[t]
    n_unrel = n - covered

    s2_u = args.h2_bg / max(1e-9, (1 - args.h2_bg))     # background variance relative to eps=1

    ids, strat, Hs, As, Qs, us, ped = [], [], [], [], [], [], []

    def new_id():
        counter[0] += 1
        return f"{name}_{counter[0]:05d}"

    # --- unrelated founders (sampled)
    if n_unrel > 0:
        Q = rng.dirichlet(args.admix_concentration * mean_q, size=n_unrel)
        A = founder_haplotypes_batch(rng, Q, cm, args.generations)
        H = draw_alleles(rng, A, P)
        for i in range(n_unrel):
            iid = new_id()
            ids.append(iid); strat.append(name)
            Hs.append(H[2 * i:2 * i + 2]); As.append(A[2 * i:2 * i + 2]); Qs.append(Q[i])
            us.append(rng.normal(0, np.sqrt(s2_u)))
            ped.append((iid, name, "0", "0", "unrelated", 1))

    # --- families
    for ftype in families:
        fid = f"{name}_F{counter[0] + 1:05d}"
        # founders needed
        n_f = {"sibpair": 2, "trio": 2, "cousin": 6, "halfsib": 3}[ftype]
        Qf = rng.dirichlet(args.admix_concentration * mean_q, size=n_f)
        Af = founder_haplotypes_batch(rng, Qf, cm, args.generations)
        Hf = draw_alleles(rng, Af, P)
        F = []  # founders: dict(iid, H, A, Q, u)
        for i in range(n_f):
            F.append(dict(iid=new_id(), H=Hf[2 * i:2 * i + 2], A=Af[2 * i:2 * i + 2],
                          Q=Qf[i], u=rng.normal(0, np.sqrt(s2_u)), father="0", mother="0"))

        def child(fa, mo):
            h0, a0 = meiosis(rng, fa["H"][0], fa["H"][1], fa["A"][0], fa["A"][1], cm)
            h1, a1 = meiosis(rng, mo["H"][0], mo["H"][1], mo["A"][0], mo["A"][1], cm)
            return dict(iid=new_id(), H=np.stack([h0, h1]), A=np.stack([a0, a1]),
                        Q=0.5 * (fa["Q"] + mo["Q"]),
                        u=0.5 * (fa["u"] + mo["u"]) + rng.normal(0, np.sqrt(s2_u / 2)),
                        father=fa["iid"], mother=mo["iid"])

        members = []  # (person, sampled)
        if ftype == "sibpair":
            c1, c2 = child(F[0], F[1]), child(F[0], F[1])
            members = [(F[0], 0), (F[1], 0), (c1, 1), (c2, 1)]
        elif ftype == "trio":
            c1 = child(F[0], F[1])
            members = [(F[0], 1), (F[1], 1), (c1, 1)]
        elif ftype == "halfsib":
            c1, c2 = child(F[0], F[1]), child(F[0], F[2])
            members = [(F[0], 0), (F[1], 0), (F[2], 0), (c1, 1), (c2, 1)]
        elif ftype == "cousin":
            s1, s2 = child(F[0], F[1]), child(F[0], F[1])        # two sibs
            c1, c2 = child(s1, F[2]), child(s2, F[3])            # each has a child with a founder
            members = [(F[0], 0), (F[1], 0), (F[2], 0), (F[3], 0), (s1, 0), (s2, 0), (c1, 1), (c2, 1)]
        for person, sampled in members:
            ped.append((person["iid"], fid, person["father"], person["mother"], ftype, sampled))
            if sampled:
                ids.append(person["iid"]); strat.append(name)
                Hs.append(person["H"]); As.append(person["A"]); Qs.append(person["Q"]); us.append(person["u"])

    return dict(ids=ids, stratum=strat, H=np.concatenate(Hs, axis=0), A=np.concatenate(As, axis=0),
                Q=np.array(Qs), u=np.array(us), ped=ped)


# --------------------------------------------------------------------------------------
# Trait
# --------------------------------------------------------------------------------------
def make_effects(rng, args, n_anc, anc_labels, strata_names):
    """Per-causal-variant, per-ancestry betas and per-stratum multipliers."""
    het_anc = args.het_anc or anc_labels[-1]
    ha = anc_labels.index(het_anc)
    base = args.effect * rng.choice([-1.0, 1.0], size=args.n_causal)
    B = np.tile(base[:, None], (1, n_anc))
    het = args.het
    if args.het_model == "scaled":
        B = base[:, None] * (1 + het * rng.normal(size=(args.n_causal, n_anc)))
    elif args.het_model == "anc_specific":
        B = base[:, None] * (1 - het) * np.ones((1, n_anc))
        B[:, ha] = base
    elif args.het_model == "sign_flip":
        B[:, ha] = base * (1 - 2 * het)
    strat_mult = {s: 1.0 for s in strata_names}
    if args.het_model == "strata":
        s_vals = np.linspace(-1, 1, len(strata_names)) if len(strata_names) > 1 else np.array([0.0])
        strat_mult = {s: 1 + het * v for s, v in zip(strata_names, s_vals)}
    return B, strat_mult, het_anc


def solve_intercept(L, target, link):
    lo, hi = -30, 30
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        val = link(mid, L)
        if val > target:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def simulate_trait(rng, args, anc_dose, la_count, Q, stratum, u, anc_labels, B, strat_mult, het_anc, age, sex):
    """anc_dose: (k, N, C) dosages at causal variants; la_count: (k, N, C)."""
    k, N, C = anc_dose.shape
    L = np.zeros(N)
    smult = np.array([strat_mult[s] for s in stratum])
    for j in range(C):
        gj = sum(B[j, a] * anc_dose[a, :, j] for a in range(k))
        L += smult * gj
    if args.la_effect != 0:
        ha = anc_labels.index(het_anc)
        la = la_count[ha].mean(axis=1)
        L += args.la_effect * (la - la.mean())
    ca = anc_labels.index(args.confound_anc or anc_labels[-1])
    L += args.confounding * (Q[:, ca] - Q[:, ca].mean())
    if args.stratum_offsets:
        offs = dict(kv.split("=") for kv in args.stratum_offsets.split(","))
        L += np.array([float(offs.get(s, 0.0)) for s in stratum])
    L += u
    L += 0.02 * (age - age.mean()) + 0.1 * (sex - 0.5)
    L += rng.normal(size=N)

    out = {}
    if args.trait_type == "quantitative":
        out[args.trait_name] = L
    elif args.trait_type == "binary":
        alpha = solve_intercept(L, args.prevalence, lambda a, L: np.mean(1 / (1 + np.exp(-(a + L)))))
        p = 1 / (1 + np.exp(-(alpha + L)))
        out[args.trait_name] = (rng.random(N) < p).astype(int)
    else:
        # Weibull: S(t) = exp(-h0 * t^shape * exp(L)); T = (-log U / (h0 exp(L)))^(1/shape)
        shape = args.weibull_shape
        h0 = 0.1
        T = (-np.log(rng.random(N)) / (h0 * np.exp(L - L.mean()))) ** (1 / shape)
        # administrative censoring time c such that mean(T > c) = censoring
        c = np.quantile(T, 1 - args.censoring)
        status = (T <= c).astype(int)
        time = np.minimum(T, c)
        out[f"{args.trait_name}_time"] = np.round(time, 4)
        out[f"{args.trait_name}_status"] = status
        out[args.trait_name] = status          # a convenience copy so the trait column exists
    return out, L


# --------------------------------------------------------------------------------------
# Writers
# --------------------------------------------------------------------------------------
def write_vcf(path, chrom, pos, ids, ref, alt, H, var_ids):
    """chrom: array of per-variant chromosome labels"""
    N = len(ids)
    with gzip.open(path, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n##source=simulate_admixed_cohort.py\n")
        for ch in dict.fromkeys(chrom.tolist()):
            fh.write(f"##contig=<ID={ch}>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ids) + "\n")
        h0 = H[0::2]; h1 = H[1::2]       # (N, M)
        lut = np.array(["0|0", "0|1", "1|0", "1|1"])
        code = (h0.astype(np.int16) * 2 + h1).T          # (M, N)
        for m in range(len(pos)):
            fh.write(f"{chrom[m]}\t{pos[m]}\t{var_ids[m]}\t{ref[m]}\t{alt[m]}\t.\tPASS\t.\tGT\t")
            fh.write("\t".join(lut[code[m]]) + "\n")


def write_msp(path, chrom, pos, cm, ids, A, anc_labels):
    """Collapse runs of identical ancestry vectors into RFMix v2 windows."""
    M = len(pos)
    with open(path, "w") as fh:
        fh.write("#Subpopulation order/codes: " + " ".join(f"{l}={i}" for i, l in enumerate(anc_labels)) + "\n")
        hap_cols = []
        for s in ids:
            hap_cols += [f"{s}.0", f"{s}.1"]
        fh.write("#chm\tspos\tepos\tsgpos\tegpos\tn snps\t" + "\t".join(hap_cols) + "\n")
        AT = A.T   # (M, 2N)
        start = 0
        for m in range(1, M + 1):
            if m == M or chrom[m] != chrom[m - 1] or not np.array_equal(AT[m], AT[start]):
                first_on_chrom = start == 0 or chrom[start - 1] != chrom[start]
                last_on_chrom = m == M or chrom[m] != chrom[m - 1]
                spos = pos[start] if first_on_chrom else (pos[start - 1] + pos[start]) // 2 + 1
                epos = pos[m - 1] if last_on_chrom else (pos[m - 1] + pos[m]) // 2
                sg = cm[start]; eg = cm[m - 1]
                fh.write(f"{chrom[start]}\t{spos}\t{epos}\t{sg:.5f}\t{eg:.5f}\t{m - start}\t"
                         + "\t".join(map(str, AT[start].tolist())) + "\n")
                start = m


def write_tractor(prefix, chrom, pos, var_ids, ref, alt, ids, hapcount, ancdose, anc_labels):
    head = "CHROM\tPOS\tID\tREF\tALT\t" + "\t".join(ids) + "\n"
    for a, lab in enumerate(anc_labels):
        with gzip.open(f"{prefix}.hapcount.{lab}.tsv.gz", "wt") as fh, \
             gzip.open(f"{prefix}.ancdose.{lab}.tsv.gz", "wt") as fd:
            fh.write(head); fd.write(head)
            hc = hapcount[a]; ds = ancdose[a]       # (M, N)
            for m in range(len(pos)):
                lead = f"{chrom[m]}\t{pos[m]}\t{var_ids[m]}\t{ref[m]}\t{alt[m]}\t"
                fh.write(lead + "\t".join(map(str, hc[m].tolist())) + "\n")
                fd.write(lead + "\t".join(map(str, ds[m].tolist())) + "\n")


# --------------------------------------------------------------------------------------
# Main simulation (importable)
# --------------------------------------------------------------------------------------
def simulate(args, write=True):
    rng = np.random.default_rng(args.seed)
    anc_labels = args.ancestries.split(",")
    k = len(anc_labels)
    strata = parse_strata(args.strata, k)
    fst = [float(x) for x in args.fst.split(",")]
    if len(fst) == 1:
        fst = fst * k
    maf_lo, maf_hi = (float(x) for x in args.maf_range.split(","))

    # variants and map
    # chromosome 1 (causal region) and, optionally, an unlinked null chromosome
    regions = [(args.chrom, args.n_variants, args.region_mb)]
    if args.n_null_variants > 0:
        regions.append((args.null_chrom, args.n_null_variants, args.null_region_mb))
    pos_l, cm_l, chrom_l, cmap_l = [], [], [], []
    for ci, (chrom, n_v, mb) in enumerate(regions):
        region_bp = int(mb * 1e6)
        pv = np.sort(rng.choice(np.arange(1, region_bp), size=n_v, replace=False)) + args.region_start
        cmv = (pv - args.region_start) / 1e6 * args.cm_per_mb
        pos_l.append(pv); cm_l.append(cmv); chrom_l += [chrom] * n_v
        cmap_l.append(cmv + 5000.0 * ci)      # 50 Morgan gap = independent segregation / ancestry chain
    pos = np.concatenate(pos_l); cm = np.concatenate(cm_l); cmap = np.concatenate(cmap_l)
    chrom_arr = np.array(chrom_l)
    M = len(pos)
    ancestral_p = rng.uniform(maf_lo, maf_hi, size=M)
    P = balding_nichols(rng, ancestral_p, fst)
    bases = np.array(list("ACGT"))
    ref = bases[rng.integers(4, size=M)]
    alt = np.array([bases[(bases.tolist().index(r) + rng.integers(1, 4)) % 4] for r in ref])
    var_ids = [f"chr{ch}:{p}:{r}:{a}" for ch, p, r, a in zip(chrom_arr, pos, ref, alt)]

    # individuals
    counter = [0]
    parts = [build_stratum(rng, name, n, q, args, cmap, P, counter) for name, n, q in strata]
    ids = sum((p["ids"] for p in parts), [])
    stratum = sum((p["stratum"] for p in parts), [])
    H = np.concatenate([p["H"] for p in parts], axis=0)
    A = np.concatenate([p["A"] for p in parts], axis=0)
    Qd = np.concatenate([p["Q"] for p in parts], axis=0)
    u = np.concatenate([p["u"] for p in parts], axis=0)
    ped = sum((p["ped"] for p in parts), [])
    N = len(ids)

    # Tractor matrices (k, M, N)
    h0, h1 = H[0::2], H[1::2]
    a0, a1 = A[0::2], A[1::2]
    hapcount = np.empty((k, M, N), dtype=np.int8)
    ancdose = np.empty((k, M, N), dtype=np.int8)
    for a in range(k):
        m0 = (a0 == a); m1 = (a1 == a)
        hapcount[a] = (m0.astype(np.int8) + m1.astype(np.int8)).T
        ancdose[a] = ((h0 * m0).astype(np.int8) + (h1 * m1).astype(np.int8)).T

    # realized global ancestry (fraction of haplotype-variants of each ancestry)
    Q = np.stack([((a0 == a).mean(axis=1) + (a1 == a).mean(axis=1)) * 0.5 for a in range(k)], axis=1)

    # causal variants
    G = (h0 + h1).astype(float)                      # (N, M)
    maf = G.mean(axis=0) / 2
    maf = np.minimum(maf, 1 - maf)
    eligible = np.where((maf >= args.causal_maf_min) & (chrom_arr == args.chrom))[0]
    if len(eligible) < args.n_causal:
        sys.exit("not enough common variants for the requested number of causal variants")
    causal = np.sort(rng.choice(eligible, size=args.n_causal, replace=False))
    strata_names = [s[0] for s in strata]
    B, strat_mult, het_anc = make_effects(rng, args, k, anc_labels, strata_names)

    age = np.round(rng.normal(8, 4, size=N).clip(0.5, 20), 1)
    sex = rng.integers(0, 2, size=N)
    trait, L = simulate_trait(rng, args,
                              ancdose[:, causal, :].transpose(0, 2, 1).astype(float),   # (k, N, C)
                              hapcount[:, causal, :].transpose(0, 2, 1).astype(float),
                              Q, stratum, u, anc_labels, B, strat_mult, het_anc, age, sex)

    # pedigree kinship (all individuals incl. hidden), subset to sampled
    ped_sorted = sorted_pedigree(ped)
    kin_ids, K = pedigree_kinship([(r[0], None if r[2] == "0" else r[2], None if r[3] == "0" else r[3])
                                   for r in ped_sorted])
    sel = [kin_ids.index(i) for i in ids]
    K = K[np.ix_(sel, sel)]

    cohort = dict(ids=ids, stratum=np.array(stratum), H=H, A=A, pos=pos, cm=cm, chrom=chrom_arr, ref=ref, alt=alt,
                  var_ids=var_ids, hapcount=hapcount, ancdose=ancdose, G=G, Q=Q, Q_design=Qd, K=K,
                  causal=causal, B=B, strat_mult=strat_mult, het_anc=het_anc, anc_labels=anc_labels,
                  trait=trait, liability=L, age=age, sex=sex, P=P, ped=ped, u=u)

    if write:
        write_outputs(args, cohort)
    return cohort


def sorted_pedigree(ped):
    """order rows so parents precede children"""
    by_id = {r[0]: r for r in ped}
    done, out = set(), []
    def visit(r):
        if r[0] in done:
            return
        for par in (r[2], r[3]):
            if par != "0" and par in by_id:
                visit(by_id[par])
        done.add(r[0]); out.append(r)
    for r in ped:
        visit(r)
    return out


def write_outputs(args, c):
    out = args.out
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    ids, k = c["ids"], len(c["anc_labels"])
    if not args.no_vcf:
        write_vcf(f"{out}.vcf.gz", c["chrom"], c["pos"], ids, c["ref"], c["alt"], c["H"], c["var_ids"])
        write_msp(f"{out}.msp.tsv", c["chrom"], c["pos"], c["cm"], ids, c["A"], c["anc_labels"])
    if not args.no_tractor:
        write_tractor(out, c["chrom"], c["pos"], c["var_ids"], c["ref"], c["alt"], ids,
                      c["hapcount"], c["ancdose"], c["anc_labels"])

    # phenotypes
    fid = {r[0]: r[1] for r in c["ped"]}
    cols = ["FID", "IID"] + list(c["trait"].keys()) + ["age", "sex", "stratum"] + [f"Q_{l}" for l in c["anc_labels"]]
    with open(f"{out}.phenotypes.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for i, iid in enumerate(ids):
            row = [fid[iid], iid] + [str(c["trait"][t][i]) for t in c["trait"]] + \
                  [str(c["age"][i]), str(c["sex"][i]), c["stratum"][i]] + [f"{c['Q'][i, a]:.4f}" for a in range(k)]
            fh.write("\t".join(row) + "\n")

    with open(f"{out}.global_ancestry.tsv", "w") as fh:
        fh.write("IID\tstratum\t" + "\t".join(f"Q_{l}" for l in c["anc_labels"]) + "\n")
        for i, iid in enumerate(ids):
            fh.write(f"{iid}\t{c['stratum'][i]}\t" + "\t".join(f"{c['Q'][i, a]:.4f}" for a in range(k)) + "\n")

    K = c["K"]
    with open(f"{out}.kinship.tsv", "w") as fh:
        fh.write("ID1\tID2\tkinship\n")
        iu = np.triu_indices(len(ids))
        for i, j in zip(*iu):
            if K[i, j] > 0:
                fh.write(f"{ids[i]}\t{ids[j]}\t{K[i, j]:.6f}\n")

    with open(f"{out}.pedigree.tsv", "w") as fh:
        fh.write("IID\tFID\tfather\tmother\tfamily_type\tsampled\n")
        for r in c["ped"]:
            fh.write("\t".join(map(str, r)) + "\n")

    with open(f"{out}.truth.tsv", "w") as fh:
        hdr = ["ID", "CHR", "POS", "REF", "ALT", "causal_index"] + [f"BETA_{l}" for l in c["anc_labels"]] + \
              [f"FREQ_{l}" for l in c["anc_labels"]] + ["MAF_pooled"] + [f"MULT_{s}" for s in c["strat_mult"]]
        fh.write("\t".join(hdr) + "\n")
        for j, m in enumerate(c["causal"]):
            maf = c["G"][:, m].mean() / 2
            row = [c["var_ids"][m], str(c["chrom"][m]), str(c["pos"][m]), c["ref"][m], c["alt"][m], str(j)] + \
                  [f"{c['B'][j, a]:.4f}" for a in range(k)] + [f"{c['P'][a, m]:.4f}" for a in range(k)] + \
                  [f"{min(maf, 1 - maf):.4f}"] + [f"{v:.3f}" for v in c["strat_mult"].values()]
            fh.write("\t".join(row) + "\n")

    params = vars(args).copy()
    params["n_sampled"] = len(ids)
    params["n_related_pairs_gt_0"] = int((np.triu(K, 1) > 0).sum())
    params["het_anc_resolved"] = c["het_anc"]
    params["strata_counts"] = {str(s): int((c["stratum"] == s).sum()) for s in dict.fromkeys(c["stratum"].tolist())}
    if args.trait_type == "binary":
        params["n_cases"] = int(c["trait"][args.trait_name].sum())
    if args.trait_type == "survival":
        params["n_events"] = int(c["trait"][f"{args.trait_name}_status"].sum())
    with open(f"{out}.sim_params.json", "w") as fh:
        json.dump(params, fh, indent=2)


def main(argv=None):
    args = get_parser().parse_args(argv)
    c = simulate(args, write=True)
    if not args.quiet:
        N = len(c["ids"])
        print(f"simulated {N} individuals, {len(c['pos'])} variants, {len(c['causal'])} causal")
        print("strata:", {str(s): int((c['stratum'] == s).sum()) for s in dict.fromkeys(c['stratum'].tolist())})
        print(f"related pairs (kinship>0): {int((np.triu(c['K'], 1) > 0).sum())}")
        t = c["trait"][args.trait_name]
        if args.trait_type == "binary":
            print(f"cases: {int(t.sum())} / {N}")
        elif args.trait_type == "survival":
            print(f"events: {int(c['trait'][args.trait_name + '_status'].sum())} / {N}")
        print("wrote", args.out + ".*")


if __name__ == "__main__":
    main()
