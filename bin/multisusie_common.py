"""
multisusie_common.py: helpers shared by the MultiSuSiE fine-mapping scripts (docs/methods/MULTISUSIE.md)

    bin/multisusie_windows.py   the loci: hits and 3 Mb windows (from the strata and the meta-analysis)
    bin/multisusie_ld.py        in-sample LD of one stratum and window (bcftools + numpy)
    bin/run_multisusie.py       MultiSuSiE on one trait x window
    bin/multisusie_merge.py     one PIP per variant and trait

Nothing here fits a model. What is here:
  - reading the pipeline's tables (their '## key=value' lines, then a tab-separated header);
  - the window arithmetic (3 Mb windows every 1 Mb, the central 1 Mb);
  - the long-range-LD regions setting;
  - the ALT-dose genotype matrix read from 'bcftools query' output, and the signed LD r of it;
  - the QC verdict file that bin/qc_gate.sh reads (the format bin/qc_assert.R writes);
  - sha256 of an input, for the run's header.
Every check fails closed: a function that cannot do its job raises InputError with the reason,
and the scripts turn that into a non-zero exit naming the file or variant.
"""

import gzip
import hashlib
import math
import os
import re

import numpy as np
import pandas as pd

# The package commit the pipeline pins (envs/gwas-py.yml; modules/local/multisusie/environment.yml)
MULTISUSIE_COMMIT = "a89e091d45297d983118438f116c3eb5bc1219ed"

# The paper's long-range-LD regions (Rossen et al. 2026, Methods: chr6 27-34 Mb, chr8 7-13 Mb, chr11 45-58 Mb).
# The paper's All of Us data are GRCh38, the bundle's build, so its bounds are used as they are. (Between hg19 and
# GRCh38 the MHC moves by about +32 kb, e.g. 28,477,797-33,448,354 vs 28,510,120-33,480,577: whole-megabase bounds
# from an hg19 source would need that shift checked; these do not.) The chr6 region holds the MHC / HLA: in a
# leukaemia study an HLA hit is reported in hits.tsv as excluded_long_range_ld and NOT fine-mapped by default
# (docs/methods/MULTISUSIE.md section 6 gives the override). A hit inside a region is not used to choose a window;
# a window is not dropped because it overlaps one.
DEFAULT_EXCLUDE = "chr6:27000000-34000000,chr8:7000000-13000000,chr11:45000000-58000000"
# The classical MHC on GRCh38 (the span a region must overlap to be labelled MHC in the counts)
MHC_GRCH38 = ("6", 28_510_120, 33_480_577)


def region_label(region):
    """'chr6:27000000-34000000 (MHC)' for a region that overlaps the MHC, else 'chrN:start-end'."""
    c, a, b = region
    lab = f"chr{c}:{a}-{b}"
    m = MHC_GRCH38
    return lab + " (MHC)" if c == m[0] and a <= m[2] and b >= m[1] else lab


class InputError(Exception):
    """An input problem: the scripts exit non-zero with this message."""


# ---------------------------------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------------------------------
def _open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def read_meta(path):
    """The leading '## key=value' lines of a table: (list of raw lines, dict key -> value)."""
    lines = []
    meta = {}
    with _open_text(path) as fh:
        for line in fh:
            if not line.startswith("##"):
                break
            line = line.rstrip("\n")
            lines.append(line)
            body = line[2:].strip()
            if "=" in body:
                k, v = body.split("=", 1)
                meta.setdefault(k.strip(), v.strip())
    return lines, meta


STR_COLS = {"STRATUM", "CHR", "ID", "REF", "ALT", "SNP", "MARKERNAME", "WINDOW_ID", "CS_ID", "SOURCE", "STATUS",
            "REASON", "HIT_IDS", "LEAD_ID", "LEAD_SOURCE", "VARIANTS", "LEAD", "IN_CENTRAL", "FLAG", "CONVERGED",
            "PIP_RULE", "PIP_WINDOW", "WINDOWS", "CHROM"}


def read_table(path, usecols=None, required=None):
    """A pipeline table: (meta lines, meta dict, DataFrame). Identifier columns stay text; the rest are numbers
    (NA, NaN and empty read as NaN). required: columns that must be present, else InputError naming them."""
    if not os.path.exists(path):
        raise InputError(f"{path}: no such file")
    lines, meta = read_meta(path)
    with _open_text(path) as fh:
        for _ in range(len(lines)):
            fh.readline()
        header = fh.readline().rstrip("\n").split("\t")
    if header == [""]:
        raise InputError(f"{path}: no column header after the '##' lines")
    if required:
        missing = [c for c in required if c not in header]
        if missing:
            raise InputError(f"{path}: lacks column(s) {', '.join(missing)}")
    cols = header if usecols is None else [c for c in header if c in set(usecols)]
    dtype = {c: str for c in cols if c in STR_COLS}
    df = pd.read_csv(path, sep="\t", skiprows=len(lines), usecols=cols, dtype=dtype,
                     na_values=["NA", "NaN", "nan", ""], keep_default_na=False,
                     compression="gzip" if path.endswith(".gz") else None)
    for c in df.columns:
        if c not in STR_COLS:
            try:
                df[c] = pd.to_numeric(df[c], errors="raise").astype("float64")
            except (ValueError, TypeError):
                df[c] = df[c].astype(str)          # a text column (e.g. a path): left as text
    return lines, meta, df


def write_table(df, path, meta_lines=(), float_format="%.6g"):
    """A table with '## ' lines first; NA written as NA. A .gz path is gzipped."""
    tmp = path + ".tmp"
    fh = gzip.open(tmp, "wt") if path.endswith(".gz") else open(tmp, "w")
    with fh:
        for m in meta_lines:
            fh.write(m if m.startswith("##") else "## " + m)
            fh.write("\n")
        df.to_csv(fh, sep="\t", index=False, na_rep="NA", float_format=float_format)
    os.replace(tmp, path)


# ---------------------------------------------------------------------------------------------------
# variants
# ---------------------------------------------------------------------------------------------------
def chrom_key(c):
    """'chr6', '6', 'CHR6' -> '6' (the comparison key; output keeps what the tables say)."""
    c = str(c).strip()
    return c[3:] if c.lower().startswith("chr") else c


def split_id(vid):
    """'chr1:12345:A:G' -> ('1', 12345, 'A', 'G'). InputError on anything else."""
    parts = str(vid).split(":")
    if len(parts) != 4 or not parts[1].isdigit():
        raise InputError(f"variant ID {vid!r} is not chr:pos:ref:alt")
    return chrom_key(parts[0]), int(parts[1]), parts[2], parts[3]


def maf_of(eaf):
    eaf = np.asarray(eaf, dtype=float)
    return np.minimum(eaf, 1.0 - eaf)


# ---------------------------------------------------------------------------------------------------
# windows
# ---------------------------------------------------------------------------------------------------
class WindowGrid:
    """Windows of `width` bp starting every `step` bp from coordinate 1 (window k: [1 + k*step, k*step + width]).
    The central part is the middle `step` bp: [1 + k*step + flank, k*step + flank + step], flank = (width - step) / 2.
    The first window's central part also takes its first `flank` bp (a hit there has no window centred on it)."""

    def __init__(self, width_bp, step_bp):
        width_bp, step_bp = int(width_bp), int(step_bp)
        if step_bp <= 0 or width_bp < step_bp or (width_bp - step_bp) % 2:
            raise InputError(f"window width {width_bp} and step {step_bp}: need width >= step > 0 and (width - step) even")
        self.width, self.step, self.flank = width_bp, step_bp, (width_bp - step_bp) // 2

    def index_of(self, pos):
        """The window whose central part holds pos (vectorised)."""
        pos = np.asarray(pos, dtype=np.int64)
        k = np.floor_divide(pos - 1 - self.flank, self.step)
        return np.maximum(k, 0)

    def bounds(self, k):
        start = 1 + k * self.step
        end = k * self.step + self.width
        cstart = 1 if k == 0 else start + self.flank
        cend = k * self.step + self.flank + self.step
        return start, end, cstart, cend


def parse_regions(text):
    """'chr6:27000000-34000000,chr8:...' -> [(chrom_key, start, end)]; '' or 'none' -> []."""
    text = (text or "").strip()
    if text.lower() in ("", "none"):
        return []
    out = []
    for item in text.split(","):
        m = re.fullmatch(r"\s*([A-Za-z0-9_]+):(\d+)-(\d+)\s*", item)
        if not m or int(m.group(2)) > int(m.group(3)):
            raise InputError(f"region {item!r}: write chr:start-end (bp, start <= end), comma-separated, or 'none'")
        out.append((chrom_key(m.group(1)), int(m.group(2)), int(m.group(3))))
    return out


def in_regions(chrom, pos, regions):
    chrom = np.asarray([chrom_key(c) for c in chrom])
    pos = np.asarray(pos, dtype=np.int64)
    hit = np.zeros(len(pos), dtype=bool)
    for c, a, b in regions:
        hit |= (chrom == c) & (pos >= a) & (pos <= b)
    return hit


# ---------------------------------------------------------------------------------------------------
# genotypes and LD
# ---------------------------------------------------------------------------------------------------
def read_bcftools_genotypes(path, want_ids=None, stream=None):
    """Genotypes from `bcftools query -H -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT]\\n'` (plain or .gz file, or
    `stream`, an open binary stream such as bcftools' stdout; `path` then only names it in messages).
    Returns (samples, keys, G, n_missing): keys 'chrom:pos:ref:alt' (chrom without 'chr'), G an int8 array
    (variants x samples) of ALT allele counts with -1 for a missing call. want_ids: keep only these keys
    (others are skipped as read). InputError on a multi-allelic site, an allele index above 1, a malformed line,
    or a key seen twice."""
    samples = None
    keys = []
    rows = []
    seen = set()
    n_missing = 0
    fh = stream if stream is not None else (gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb"))
    try:
        for raw in fh:
            raw = raw.rstrip(b"\n")
            if raw.startswith(b"#"):
                cols = raw.decode().lstrip("#").split("\t")
                samples = [re.sub(r"^\[\d+\]", "", c).rsplit(":GT", 1)[0] for c in cols[4:]]
                continue
            if samples is None:
                raise InputError(f"{path}: no '#' header line (run bcftools query with -H)")
            parts = raw.split(b"\t", 4)
            if len(parts) < 4:
                raise InputError(f"{path}: malformed line {raw[:80]!r}")
            chrom, pos, ref, alt = (p.decode() for p in parts[:4])
            if "," in alt:
                raise InputError(f"{path}: {chrom}:{pos} has several ALT alleles ({alt}); the bundle's genotypes are biallelic")
            key = f"{chrom_key(chrom)}:{pos}:{ref}:{alt}"
            if want_ids is not None and key not in want_ids:
                continue
            if key in seen:
                raise InputError(f"{path}: variant {key} appears twice")
            seen.add(key)
            gt = parts[4] if len(parts) == 5 else b""
            n = len(samples)
            if n == 0:
                g = np.zeros(0, dtype=np.int8)
            elif len(gt) == 4 * n - 1:            # every call 3 characters: 0|1, 1/1, .|.
                a = np.frombuffer(gt + b"\t", dtype=np.uint8).reshape(n, 4)
                g = _calls_to_count(a[:, 0], a[:, 2], a[:, 1], key, path)
            else:                                   # haploid or odd calls: one at a time
                g = np.empty(n, dtype=np.int8)
                fields = gt.split(b"\t")
                if len(fields) != n:
                    raise InputError(f"{path}: {key} has {len(fields)} genotype fields for {n} samples")
                for i, f in enumerate(fields):
                    alle = re.split(rb"[|/]", f)
                    if any(x == b"." for x in alle):
                        g[i] = -1
                        continue
                    if any(x not in (b"0", b"1") for x in alle):
                        raise InputError(f"{path}: {key} sample {samples[i]} has genotype {f.decode()!r}: only 0 and 1 alleles are read")
                    g[i] = sum(x == b"1" for x in alle)
            n_missing += int(np.sum(g < 0))
            keys.append(key)
            rows.append(g)
    finally:
        if stream is None:
            fh.close()
    if samples is None:
        raise InputError(f"{path}: empty (no header)")
    G = np.vstack(rows) if rows else np.zeros((0, len(samples)), dtype=np.int8)
    return samples, keys, G, n_missing


def _calls_to_count(c1, c2, sep, key, path):
    zero, one, dot = ord("0"), ord("1"), ord(".")
    if not np.all((sep == ord("|")) | (sep == ord("/"))):
        raise InputError(f"{path}: {key} has a genotype that is not two alleles separated by | or /")
    miss = (c1 == dot) | (c2 == dot)
    bad = ~miss & (~np.isin(c1, (zero, one)) | ~np.isin(c2, (zero, one)))
    if bad.any():
        raise InputError(f"{path}: {key} has an allele index other than 0 and 1 (a multi-allelic record?)")
    g = (c1 == one).astype(np.int8) + (c2 == one).astype(np.int8)
    g[miss] = -1
    return g


def standardize(G):
    """int8 ALT counts (variants x samples, -1 missing) -> float32 Z (samples x variants), each column mean 0 and
    sum of squares n (missing calls mean-imputed, so they add nothing); a monomorphic column is all zeros.
    Returns (Z, alt_freq, polymorphic mask)."""
    G = np.asarray(G)
    X = G.T.astype(np.float32)
    miss = X < 0
    X[miss] = np.nan
    mean = np.nanmean(X, axis=0) if X.shape[0] else np.zeros(X.shape[1], dtype=np.float32)
    mean = np.where(np.isnan(mean), 0.0, mean).astype(np.float32)
    X = np.where(miss, mean, X)
    X -= mean
    sd = np.sqrt(np.mean(X * X, axis=0))
    poly = sd > 1e-6
    X[:, poly] /= sd[poly]
    X[:, ~poly] = 0.0
    return X.astype(np.float32, copy=False), mean / 2.0, poly


def ld_from_z(Z, poly):
    """Signed r on the ALT dose from standardized genotypes: float32, dense; NaN rows/columns for monomorphic
    variants. Checked: symmetric and a unit diagonal (polymorphic variants), else InputError."""
    n = Z.shape[0]
    R = (Z.T @ Z) / np.float32(n)
    R = R.astype(np.float32, copy=False)
    R = (R + R.T) / np.float32(2)            # exact symmetry after float32 rounding
    np.clip(R, -1.0, 1.0, out=R)
    idx = np.flatnonzero(poly)
    R[idx, idx] = 1.0
    bad = np.flatnonzero(~poly)
    R[bad, :] = np.nan
    R[:, bad] = np.nan
    check_ld(R, poly)
    return R


def adjust_for_covariates(Z, C, tol=1e-6):
    """Standardized genotypes Z (samples x variants) with the covariates C (samples x q; an intercept is added)
    regressed out of each column, then restandardized (sum of squares n). This is the genotype the stratum's
    covariate-adjusted estimates saw: for the linear score and the Cox efficient score alike, a variant's information
    given the covariates is about n (or the events) x Var(X | covariates), so the LD that matches the estimates is the
    correlation after the covariates are removed (as SuSiE-RSS asks for in-sample LD; Zou et al. 2022).
    C may be None (or have no columns): the intercept only, which Z (centred) already has.
    Returns (Z_adj float32, poly_adj): a column constant after the adjustment is all zeros and poly_adj False."""
    n = Z.shape[0]
    C1 = np.ones((n, 1))
    if C is not None and np.asarray(C).size:
        C = np.asarray(C, dtype=np.float64)
        if C.shape[0] != n:
            raise InputError(f"covariate matrix has {C.shape[0]} rows for {n} samples")
        if not np.all(np.isfinite(C)):
            raise InputError("covariate matrix has missing or infinite values")
        C1 = np.column_stack([C1, C])
    U, sv, _ = np.linalg.svd(C1, full_matrices=False)
    U = U[:, sv > tol * sv[0]].astype(np.float32)          # an orthonormal basis of the covariates' span
    Za = Z - U @ (U.T @ Z)
    sd = np.sqrt(np.mean(Za * Za, axis=0))
    poly = sd > 1e-6
    Za[:, poly] /= sd[poly]
    Za[:, ~poly] = 0.0
    return Za.astype(np.float32, copy=False), poly


def ld_change_max(Z_raw, Z_adj, poly, block=2048):
    """max |R_raw - R_adj| over pairs of variants polymorphic in both (blocks of columns, so no second P x P matrix)."""
    n = Z_raw.shape[0]
    idx = np.flatnonzero(poly)
    if len(idx) == 0 or n == 0:
        return 0.0
    A, B = (Z_raw, Z_adj) if len(idx) == Z_raw.shape[1] else (Z_raw[:, idx], Z_adj[:, idx])
    out = 0.0
    for j0 in range(0, len(idx), block):
        j1 = min(len(idx), j0 + block)
        d = (A.T @ A[:, j0:j1] - B.T @ B[:, j0:j1]) / np.float32(n)
        out = max(out, float(np.max(np.abs(d))))
    return out


def check_ld(R, poly=None, tol=1e-4):
    """InputError unless R is square, symmetric (NaN where NaN) and has a unit diagonal on the polymorphic variants."""
    R = np.asarray(R)
    if R.ndim != 2 or R.shape[0] != R.shape[1]:
        raise InputError(f"LD matrix is {R.shape}, not square")
    if poly is None:
        poly = ~np.isnan(np.diag(R))
    sub = R[np.ix_(poly, poly)]
    if sub.size:
        if np.isnan(sub).any():
            raise InputError("LD matrix has NaN between polymorphic variants")
        if np.max(np.abs(sub - sub.T)) > tol:
            raise InputError(f"LD matrix is not symmetric (largest |R - R'| {np.max(np.abs(sub - sub.T)):.3g})")
        if np.max(np.abs(np.diag(sub) - 1.0)) > tol:
            raise InputError("LD matrix diagonal is not 1")
        if np.max(np.abs(sub)) > 1.0 + tol:
            raise InputError("LD matrix has |r| > 1")
    return True


# ---------------------------------------------------------------------------------------------------
# records
# ---------------------------------------------------------------------------------------------------
def sha256(path, block=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(block)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def qc_assert(check_id, verdict, n, message, tag=None, qc_dir=None):
    """File one QC verdict (PASS / FAIL / INFO) where bin/qc_gate.sh reads them: <GWAS_QC_DIR>/assertions.d/<id>.<tag>.tsv,
    one row 'id verdict n message' (the format bin/qc_assert.R writes). Nothing is filed without a QC directory
    (the run by hand); the verdict is printed either way."""
    if verdict not in ("PASS", "FAIL", "INFO"):
        raise ValueError(verdict)
    message = re.sub(r"[\t\n]+", " ", str(message))
    print(f"QC {check_id}: {verdict} (n={n}) {message}")
    qc_dir = qc_dir if qc_dir is not None else os.environ.get("GWAS_QC_DIR", "")
    if not qc_dir:
        return None
    d = os.path.join(qc_dir, "assertions.d")
    os.makedirs(d, exist_ok=True)
    tag = re.sub(r"[^A-Za-z0-9_.-]", "_", tag or f"py{os.getpid()}")
    path = os.path.join(d, f"{check_id}.{tag}.tsv")
    with open(path + ".tmp", "w") as fh:
        fh.write(f"{check_id}\t{verdict}\t{n}\t{message}\n")
    os.replace(path + ".tmp", path)
    return path


def fmt(x, digits=6):
    if x is None or (isinstance(x, float) and (math.isnan(x) or math.isinf(x))):
        return "NA"
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    return f"{float(x):.{digits}g}"
