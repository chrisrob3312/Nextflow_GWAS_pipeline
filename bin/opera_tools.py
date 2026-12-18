#!/usr/bin/env python3
"""OPERA (Wu et al. 2023, Cell Genomics 3:100344, PMID 37601976) around the pipeline's own tables.

OPERA is the program of github.com/wuyangf7/OPERA (the static binary opera_Linux from opera_Linux.zip; the
container is containers/opera/Dockerfile). This script never computes a posterior itself: it writes OPERA's
inputs, runs OPERA, checks every file OPERA must write, and turns OPERA's own output into tables. When OPERA
or one of its inputs is missing, it stops with an error (exit 2) and writes no result.

Subcommands
  make-ma     GWAS table -> GCTA-COJO .ma (SNP A1 A2 freq b se p N), SNP IDs renamed to the LD reference's .bim IDs
  make-query  one standardised QTL dataset -> SMR/OPERA query file (14 columns), the same SNP IDs, probe IDs
              made unique per dataset (<dataset>__<gene>) with a probe map
  make-besd   query file -> BESD (opera --qfile <q> --make-besd --out <prefix>; OPERA's own copy of SMR's
              data-management code, SMR.cpp / make_besd_byQfile in the OPERA source)
  run         stage 1 (--estimate-pi, genome-wide) then stage 2 per chromosome (--prior-pi-file /
              --prior-var-file, --print-smr-res, --print-combo-ppa-res), then parse
  parse       OPERA's output files -> <prefix>.opera.tsv (OPERA's reported associations), .opera.combo.tsv
              (every combination's PPA), .opera.smr.tsv (pairwise SMR + HEIDI), .opera.priors.tsv

OPERA's file names and columns, as written by OPERA.cpp (checked in the source, main branch, Dec 2026):
  <out>.pi    "Posteriors  Pi1(0:0) Pi2(0:1) ..." then rows Mean, SD          (stage 1)
  <out>.var   "Variance  v1 v2 ..."                                            (stage 1)
  <out>_<k>_expos_assoc.ppa   Chr [GWAS_SNP GWAS_bp] Expo1_ID Expo1_bp ... PPA(1,..,k) p_HEIDI(1,..,k)
              (Expo<j> there is the j-th exposure OF THE COMBINATION; rows pass PPA >= --thresh-ppa and
              p_HEIDI >= --thresh-heidi)
  <out>_combo.res  Chr [GWAS_SNP GWAS_bp] Expo1_ID Expo1_bp .. ExpoM_ID ExpoM_bp PPA(0) PPA(1) .. PPA(1,..,M)
              p_HEIDI(1) .. p_HEIDI(1,..,M)  (Expo<j> = the j-th BESD of --besd-flist; NA where missing)
  <out>.smr   probeID ProbeChr Gene Probe_bp topSNP topSNP_chr topSNP_bp A1 A2 Freq b_GWAS se_GWAS p_GWAS
              b_eQTL se_eQTL p_eQTL b_SMR se_SMR p_SMR p_HEIDI nsnp_HEIDI
The README's stage commands are followed as written (stage 1: --besd-flist --gwas-summary --bfile/--mbfile
--estimate-pi --out; stage 2: the same plus --chr --prior-pi-file --prior-var-file).

Tested by tests/test_opera_tools.py with a fake opera that writes files in the formats above.
"""
import argparse
import glob
import gzip
import math
import os
import re
import shutil
import subprocess
import sys

import pandas as pd

PROBE_SEP = '__'


def refuse(msg, code=2):
    print(f"REFUSED: {msg}", file=sys.stderr)
    sys.exit(code)


def read_table(path):
    return pd.read_csv(path, sep='\t', compression='gzip' if str(path).endswith('.gz') else None,
                       low_memory=False, comment=None)


def first_col(df, names):
    for n in names:
        if n in df.columns:
            return n
    return None


def norm_chr(s):
    # '1', 'chr1', 1 and 1.0 (a column pandas read as float) are one chromosome
    return s.astype(str).str.replace('^chr', '', regex=True, flags=re.I).str.replace(r'\.0$', '', regex=True).str.upper()


def p_from_z(beta, se):
    out = []
    for b, s in zip(beta, se):
        try:
            z = float(b) / float(s)
            out.append(math.erfc(abs(z) / math.sqrt(2.0)))
        except (TypeError, ValueError, ZeroDivisionError):
            out.append(float('nan'))
    return out


# ---------------------------------------------------------------------------------------------------------
# LD reference .bim: the SNP IDs every OPERA input must share
# ---------------------------------------------------------------------------------------------------------
def read_bims(bims):
    frames = []
    for b in bims:
        if not os.path.exists(b):
            refuse(f"LD reference .bim not found: {b}")
        frames.append(pd.read_csv(b, sep=r'\s+', header=None, dtype=str,
                                  names=['chr', 'id', 'cm', 'bp', 'a1', 'a2']))
    bim = pd.concat(frames, ignore_index=True)
    if len(bim) == 0:
        refuse(f"LD reference .bim is empty: {', '.join(bims)}")
    bim['chr'] = norm_chr(bim['chr'])
    bim['a1'] = bim['a1'].str.upper()
    bim['a2'] = bim['a2'].str.upper()
    bim['key'] = bim['chr'] + ':' + bim['bp'].astype(str) + ':' + \
        [':'.join(sorted(p)) for p in zip(bim['a1'], bim['a2'])]
    dup = bim['key'].duplicated(keep=False)
    if dup.any():
        print(f"NOTE: {int(dup.sum())} LD-reference rows share a position and allele pair with another row; "
              "variants at those positions are not used (which of the rows the data mean cannot be told)",
              file=sys.stderr)
    return bim[~dup].set_index('key')


def match_to_bim(df, bim, chr_c, pos_c, a_c, b_c):
    """df rows -> LD-reference IDs by chr, position and the unordered allele pair. Returns (ids, n_unmatched)."""
    key = norm_chr(df[chr_c]) + ':' + df[pos_c].astype(str).str.replace(r'\.0$', '', regex=True) + ':' + \
        [':'.join(sorted(p)) for p in zip(df[a_c].astype(str).str.upper(), df[b_c].astype(str).str.upper())]
    ids = key.map(bim['id'])
    return ids, int(ids.isna().sum())


# ---------------------------------------------------------------------------------------------------------
# make-ma
# ---------------------------------------------------------------------------------------------------------
GWAS_COLS = {
    'chr': ['CHR', 'chr', '#CHROM', 'CHROM', 'chrom', 'chromosome'],
    'pos': ['POS', 'pos', 'BP', 'bp', 'GENPOS', 'position'],
    'ea': ['ALT', 'EA', 'effect_allele', 'ALLELE1', 'alt', 'A1'],
    'oa': ['REF', 'OA', 'other_allele', 'ALLELE0', 'ref', 'A2'],
    'beta': ['BETA', 'beta', 'b'],
    'se': ['SE', 'se'],
    'p': ['P', 'p', 'PVAL', 'pval', 'pvalue'],
    'freq': ['EAF', 'A1FREQ', 'FREQ', 'freq', 'AF', 'eaf'],
    'n': ['N', 'n', 'NMISS', 'OBS_CT'],
}


def make_ma(args):
    g = read_table(args.gwas)
    col = {}
    for k, names in GWAS_COLS.items():
        given = getattr(args, f'{k}_col', None)
        if given:
            if given not in g.columns:
                refuse(f"{args.gwas}: --{k}-col {given} is not a column (it has: {', '.join(map(str, g.columns[:30]))})")
            col[k] = given
        else:
            col[k] = first_col(g, names)
    # A Tractor table carries BETA_TOTAL / SE_TOTAL / SE_P_TOTAL, not BETA / SE. Which of them OPERA should get
    # is an owner decision (see subworkflows/colocalization): it is never picked here, it must be named
    missing = [k for k in ('chr', 'pos', 'ea', 'oa', 'beta', 'se') if col[k] is None]
    if missing:
        refuse(f"{args.gwas}: no {' / '.join(missing)} column (looked for "
               + '; '.join('|'.join(GWAS_COLS[k]) for k in missing)
               + "); a Tractor / POOLED table must be given its effect columns explicitly (--beta-col, --se-col, --p-col)")
    if col['n'] is None and args.n is None:
        refuse(f"{args.gwas}: no N column and no --n: OPERA's .ma needs the sample size per variant")
    bim = read_bims(args.bim)
    ids, n_unmatched = match_to_bim(g, bim, col['chr'], col['pos'], col['ea'], col['oa'])
    beta = pd.to_numeric(g[col['beta']], errors='coerce')
    se = pd.to_numeric(g[col['se']], errors='coerce')
    p = pd.to_numeric(g[col['p']], errors='coerce') if col['p'] else pd.Series(p_from_z(beta, se), index=g.index)
    freq = pd.to_numeric(g[col['freq']], errors='coerce') if col['freq'] else pd.Series(float('nan'), index=g.index)
    n = pd.to_numeric(g[col['n']], errors='coerce') if col['n'] else pd.Series(float(args.n), index=g.index)
    ma = pd.DataFrame({'SNP': ids, 'A1': g[col['ea']].astype(str).str.upper(), 'A2': g[col['oa']].astype(str).str.upper(),
                       'freq': freq, 'b': beta, 'se': se, 'p': p, 'N': n})
    bad = ma['SNP'].isna() | ma['b'].isna() | ~(ma['se'] > 0) | ma['p'].isna() | ma['N'].isna()
    n_bad_values = int((bad & ma['SNP'].notna()).sum())
    ma = ma[~bad]
    dup = ma['SNP'].duplicated(keep=False)
    n_dup = int(dup.sum())
    ma = ma[~dup]
    if len(ma) == 0:
        refuse(f"{args.gwas}: no variant left for OPERA ({n_unmatched} not in the LD reference, {n_bad_values} without "
               f"beta / positive se / p / N, {n_dup} duplicated)")
    if not col['freq']:
        print("NOTE: the GWAS has no effect-allele frequency column: freq is NA in the .ma (OPERA warns and does not "
              "use it)", file=sys.stderr)
    ma.to_csv(args.out, sep='\t', index=False, na_rep='NA', float_format='%.6g')
    msg = (f"make-ma: {len(ma)} variants written to {args.out}; {n_unmatched} not in the LD reference, "
           f"{n_bad_values} without beta / positive se / p / N, {n_dup} duplicated (all copies dropped); "
           f"columns used: beta={col['beta']} se={col['se']} p={col['p'] or '2*Phi(-|beta/se|)'} "
           f"freq={col['freq'] or 'NA'} N={col['n'] or args.n}")
    print(msg)
    if args.log:
        with open(args.log, 'a') as fh:
            fh.write(msg + '\n')


# ---------------------------------------------------------------------------------------------------------
# make-query
# ---------------------------------------------------------------------------------------------------------
GENE_POS_COLS = {'chr': ['gene_chr', 'probe_chr', 'phenotype_chr'],
                 'bp': ['gene_pos', 'gene_start', 'tss', 'probe_bp', 'phenotype_pos'],
                 'strand': ['strand', 'orientation', 'gene_strand']}


def safe_id(s):
    return re.sub(r'[\s,]+', '_', str(s))


def make_query(args):
    q = read_table(args.qtl)
    if 'dataset' in q.columns and args.dataset:
        q = q[q['dataset'].astype(str) == args.dataset]
    if len(q) == 0:
        refuse(f"{args.qtl}: no rows for dataset {args.dataset}")
    need = [c for c in ('chr', 'pos', 'ref', 'alt', 'gene', 'beta', 'se') if c not in q.columns]
    if need:
        refuse(f"{args.qtl} ({args.dataset}): no {' / '.join(need)} column; OPERA needs positions and alleles "
               "(it checks alleles against the GWAS and the LD reference) and gene, beta, se")
    if args.qtl_type and 'qtl_type' in q.columns:
        q = q[q['qtl_type'].astype(str) == args.qtl_type]
    # probe (gene) position: the table's own column, else --gene-pos, else the gene is not usable
    pc = {k: first_col(q, v) for k, v in GENE_POS_COLS.items()}
    q = q.copy()
    q['_pchr'] = q[pc['chr']] if pc['chr'] else pd.NA
    q['_pbp'] = q[pc['bp']] if pc['bp'] else pd.NA
    q['_strand'] = q[pc['strand']] if pc['strand'] else pd.NA
    if args.gene_pos:
        gp = read_table(args.gene_pos)
        gneed = [c for c in ('gene', 'chr', 'bp') if c not in gp.columns]
        if gneed:
            refuse(f"--gene-pos {args.gene_pos}: no {' / '.join(gneed)} column (needs gene, chr, bp; strand optional)")
        gp = gp.drop_duplicates('gene').set_index('gene')
        miss = q['_pbp'].isna()
        q.loc[miss, '_pchr'] = q.loc[miss, 'gene'].map(gp['chr'])
        q.loc[miss, '_pbp'] = q.loc[miss, 'gene'].map(gp['bp'])
        if 'strand' in gp.columns:
            q.loc[miss, '_strand'] = q.loc[miss, 'gene'].map(gp['strand'])
    no_pos = q['_pbp'].isna() | q['_pchr'].isna()
    genes_no_pos = sorted(q.loc[no_pos, 'gene'].astype(str).unique())
    q = q[~no_pos]
    if len(q) == 0:
        refuse(f"{args.qtl} ({args.dataset}): no gene has a position (OPERA's query needs Probe_Chr and Probe_bp): "
               "give the table gene_chr + gene_pos (or tss) columns, or --gene-pos gene/chr/bp")
    bim = read_bims(args.bim)
    ids, n_unmatched = match_to_bim(q, bim, 'chr', 'pos', 'alt', 'ref')
    q['_snp'] = ids
    q = q[q['_snp'].notna()]
    q['_beta'] = pd.to_numeric(q['beta'], errors='coerce')
    q['_se'] = pd.to_numeric(q['se'], errors='coerce')
    q = q[q['_beta'].notna() & (q['_se'] > 0)]
    if 'pvalue' in q.columns:
        q['_p'] = pd.to_numeric(q['pvalue'], errors='coerce')
    else:
        q['_p'] = p_from_z(q['_beta'], q['_se'])
    freq_c = first_col(q, ['eaf', 'freq', 'alt_freq', 'af'])
    ds = args.dataset or (str(q['dataset'].iloc[0]) if 'dataset' in q.columns else 'qtl')
    q['_probe'] = safe_id(ds) + PROBE_SEP + q['gene'].astype(str).map(safe_id)
    dup = q.duplicated(subset=['_snp', '_probe'], keep=False)
    n_dup = int(dup.sum())
    q = q[~dup]
    if len(q) == 0:
        refuse(f"{args.qtl} ({ds}): no row left for OPERA ({n_unmatched} variants not in the LD reference, "
               f"{n_dup} duplicated SNP-probe rows)")
    gname = q['gene_name'] if 'gene_name' in q.columns else q['gene']
    out = pd.DataFrame({
        'SNP': q['_snp'], 'Chr': norm_chr(q['chr']), 'BP': q['pos'].astype(str).str.replace(r'\.0$', '', regex=True),
        'A1': q['alt'].astype(str).str.upper(), 'A2': q['ref'].astype(str).str.upper(),
        'Freq': pd.to_numeric(q[freq_c], errors='coerce') if freq_c else float('nan'),
        'Probe': q['_probe'], 'Probe_Chr': norm_chr(q['_pchr'].astype(str)),
        'Probe_bp': pd.to_numeric(q['_pbp'], errors='coerce').astype('Int64'),
        'Gene': gname.astype(str).map(safe_id),
        'Orientation': q['_strand'].astype(object).where(q['_strand'].notna(), 'NA'),
        'b': q['_beta'], 'se': q['_se'], 'p': q['_p']})
    # OPERA refuses a frequency of 0 or 1; such a value becomes NA (OPERA then does not use it)
    out.loc[~((out['Freq'] > 1e-8) & (out['Freq'] < 1)), 'Freq'] = float('nan')
    out.to_csv(args.out, sep='\t', index=False, na_rep='NA', float_format='%.6g')
    pm = q[['_probe', 'gene']].drop_duplicates().rename(columns={'_probe': 'probe_id'})
    pm.insert(1, 'dataset', ds)
    pm.insert(2, 'qtl_type', args.qtl_type or (str(q['qtl_type'].iloc[0]) if 'qtl_type' in q.columns else 'NA'))
    pm.to_csv(args.probe_map, sep='\t', index=False)
    msg = (f"make-query {ds}: {len(out)} rows, {out['Probe'].nunique()} probes written to {args.out}; "
           f"{n_unmatched} rows not in the LD reference, {n_dup} duplicated SNP-probe rows dropped, "
           f"{len(genes_no_pos)} genes without a position left out" +
           (f" ({', '.join(genes_no_pos[:10])}{', ...' if len(genes_no_pos) > 10 else ''})" if genes_no_pos else '') +
           ('' if freq_c else '; no effect-allele frequency column: Freq NA'))
    print(msg)
    if args.log:
        with open(args.log, 'a') as fh:
            fh.write(msg + '\n')


# ---------------------------------------------------------------------------------------------------------
# running OPERA
# ---------------------------------------------------------------------------------------------------------
def find_opera(given):
    cand = given or os.environ.get('OPERA_BIN') or shutil.which('opera') or shutil.which('opera_Linux')
    if not cand or not (os.path.isfile(cand) and os.access(cand, os.X_OK)):
        refuse("the OPERA program is not available (looked at --opera, $OPERA_BIN, then opera / opera_Linux on PATH). "
               "Build containers/opera/Dockerfile or install opera_Linux from github.com/wuyangf7/OPERA. "
               "No OPERA result is written without it")
    return cand


def run_cmd(cmd, log):
    with open(log, 'a') as fh:
        fh.write('$ ' + ' '.join(cmd) + '\n')
        fh.flush()
        rc = subprocess.call(cmd, stdout=fh, stderr=subprocess.STDOUT)
        fh.write(f'[exit {rc}]\n')
    if rc != 0:
        tail = open(log).read().splitlines()[-15:]
        refuse(f"OPERA exited {rc}: {' '.join(cmd)}\n" + '\n'.join(tail), code=1)


def ld_args(bfile, mbfile):
    if mbfile:
        return ['--mbfile', mbfile]
    if bfile:
        return ['--bfile', bfile]
    refuse("no LD reference: --bfile (PLINK prefix) or --mbfile (list of per-chromosome prefixes) of the GWAS "
           "stratum's own ancestry group")


def make_besd(args):
    opera = find_opera(args.opera)
    if not os.path.exists(args.query):
        refuse(f"query file not found: {args.query}")
    run_cmd([opera, '--qfile', args.query, '--make-besd', '--out', args.out], args.log or (args.out + '.make_besd.log'))
    for ext in ('.besd', '.esi', '.epi'):
        if not os.path.exists(args.out + ext):
            refuse(f"opera --make-besd exited 0 but did not write {args.out + ext}", code=1)
    print(f"make-besd: {args.out}.besd / .esi / .epi")


def read_exposures(path):
    ex = pd.read_csv(path, sep='\t', dtype=str)
    need = [c for c in ('besd_prefix', 'dataset', 'qtl_type', 'probe_map') if c not in ex.columns]
    if need:
        refuse(f"{path}: no {' / '.join(need)} column (one row per exposure, in --besd-flist order)")
    if len(ex) == 0:
        refuse(f"{path}: no exposure")
    for p in ex['besd_prefix']:
        for ext in ('.besd', '.esi', '.epi'):
            if not os.path.exists(p + ext):
                refuse(f"BESD file missing: {p + ext}")
    return ex


def epi_chromosomes(ex):
    chrs = set()
    for p in ex['besd_prefix']:
        epi = pd.read_csv(p + '.epi', sep=r'\s+', header=None, dtype=str)
        chrs |= set(norm_chr(epi[0]))
    return sorted(chrs, key=lambda c: (not c.isdigit(), int(c) if c.isdigit() else 0, c))


def remove_stale(paths):
    # a file left by an earlier run must never pass for this run's output
    for p in paths:
        if os.path.exists(p):
            os.remove(p)


def run(args):
    opera = find_opera(args.opera)
    ex = read_exposures(args.exposures)
    if not os.path.exists(args.gwas_ma):
        refuse(f"GWAS .ma not found: {args.gwas_ma}")
    ld = ld_args(args.bfile, args.mbfile)
    remove_stale([args.out + s for s in ('.opera.tsv', '.opera.combo.tsv', '.opera.smr.tsv', '.opera.priors.tsv',
                                         '.opera.exposures.tsv', '.opera.stage2_prefixes.txt')])
    log = args.out + '.opera.log'
    open(log, 'w').close()
    flist = args.out + '.besd_flist.txt'
    with open(flist, 'w') as fh:
        fh.write('\n'.join(ex['besd_prefix']) + '\n')
    common = ['--besd-flist', flist, '--gwas-summary', args.gwas_ma] + ld + ['--thread-num', str(args.threads)]
    if args.sample_overlap:
        common.append('--sample-overlap')
    # stage 1: global frequencies of the association patterns (genome-wide LD reference)
    if args.prior_pi_file or args.prior_var_file:
        if not (args.prior_pi_file and args.prior_var_file):
            refuse("--prior-pi-file and --prior-var-file go together (both from one stage-1 run)")
        pi, var = args.prior_pi_file, args.prior_var_file
        for f in (pi, var):
            if not os.path.exists(f):
                refuse(f"stage-1 file not found: {f}")
    else:
        s1 = args.out + '.stage1'
        remove_stale([s1 + '.pi', s1 + '.var', s1 + '.rho'])
        run_cmd([opera] + common + ['--estimate-pi', '--out', s1], log)
        pi, var = s1 + '.pi', s1 + '.var'
        for f in (pi, var):
            if not os.path.exists(f):
                refuse(f"OPERA stage 1 exited 0 but did not write {f}", code=1)
    rho = args.out + '.stage1.rho'
    # stage 2: per chromosome, with the stage-1 priors
    chrs = args.chr or epi_chromosomes(ex)
    stage2, logs = [], []
    for c in chrs:
        o = f"{args.out}.chr{c}"
        remove_stale([o + '_combo.res', o + '.smr', o + '.prop', o + '.log'] + glob.glob(o + '_*_expos_assoc.ppa'))
        cmd = [opera] + common + ['--chr', str(c), '--prior-pi-file', pi, '--prior-var-file', var,
                                  '--print-smr-res', '--print-combo-ppa-res',
                                  '--thresh-ppa', str(args.thresh_ppa), '--thresh-heidi', str(args.thresh_heidi),
                                  '--out', o]
        if args.sample_overlap and os.path.exists(rho):
            cmd += ['--rho-file', rho]
        if args.gwas_loci:
            cmd += ['--extract-gwas-loci', args.gwas_loci]
        run_cmd(cmd, o + '.log')
        with open(log, 'a') as fh:
            fh.write(open(o + '.log', errors='replace').read())
        if not os.path.exists(o + '_combo.res'):
            refuse(f"OPERA stage 2 (chr {c}) exited 0 but did not write {o}_combo.res", code=1)
        stage2.append(o)
        logs.append(o + '.log')
    with open(args.out + '.opera.stage2_prefixes.txt', 'w') as fh:
        fh.write('\n'.join(stage2) + '\n')
    do_parse(ex, stage2, pi, var, logs, args.out, args.thresh_ppa, args.thresh_heidi)


# ---------------------------------------------------------------------------------------------------------
# parse
# ---------------------------------------------------------------------------------------------------------
PPA_RE = re.compile(r'^PPA\(([0-9,]+)\)$')
HEIDI_RE = re.compile(r'^p_HEIDI\(([0-9,]+)\)$')


def probe_lookup(ex):
    frames = [pd.read_csv(p, sep='\t', dtype=str) for p in ex['probe_map']]
    pm = pd.concat(frames, ignore_index=True).drop_duplicates('probe_id')
    return pm.set_index('probe_id')


def read_opera_table(path):
    # OPERA writes tab-separated text with a header; an empty result is a header-only file
    return pd.read_csv(path, sep='\t', dtype=str, na_values=['NA'], keep_default_na=False)


def parse_pi(pi):
    d = read_opera_table(pi)
    if 'Posteriors' not in d.columns or 'Mean' not in set(d['Posteriors']):
        refuse(f"{pi}: not an OPERA .pi file (no Posteriors / Mean)", code=1)
    rows = []
    for c in d.columns[1:]:
        m = re.match(r'^Pi(\d+)\(([0-9:]+)\)$', c)
        if not m:
            refuse(f"{pi}: unexpected column {c}", code=1)
        rows.append({'parameter': 'pi', 'index': m.group(1), 'pattern': m.group(2),
                     'mean': float(d.loc[d['Posteriors'] == 'Mean', c].iloc[0]),
                     'sd': float(d.loc[d['Posteriors'] == 'SD', c].iloc[0]) if 'SD' in set(d['Posteriors']) else float('nan')})
    return rows


def parse_var(var):
    with open(var) as fh:
        parts = fh.read().split()
    if not parts or parts[0] != 'Variance':
        refuse(f"{var}: not an OPERA .var file", code=1)
    return [{'parameter': 'prior_variance', 'index': str(i + 1), 'pattern': '', 'mean': float(v), 'sd': float('nan')}
            for i, v in enumerate(parts[1:])]


def log_rates(log, prefix):
    """OPERA's log lines: 'The estimated FDR is x for combinatorial associations between k exposure(s) ...'.
    One stage-2 run (one chromosome) per log; the estimate is OPERA's, for that run."""
    out = []
    if not log or not os.path.exists(log):
        return out
    for line in open(log, errors='replace'):
        m = re.search(r'The estimated (FDR|FPR) is ([0-9.eE+-]+|nan|-?inf) for combinatorial associations between '
                      r'(\d+) exposure', line)
        if m:
            out.append({'parameter': m.group(1).lower(), 'index': m.group(3),
                        'pattern': f'OPERA log of {os.path.basename(prefix)} (k = number of exposures)',
                        'mean': float(m.group(2)), 'sd': float('nan')})
    return out


def do_parse(ex, prefixes, pi, var, logs, out, thresh_ppa, thresh_heidi):
    pm = probe_lookup(ex)
    n_exp = len(ex)

    def ds_of(probe):
        if pd.isna(probe) or probe not in pm.index:
            return (None, None, None)
        r = pm.loc[probe]
        return (r['dataset'], r['qtl_type'], r['gene'])

    # 1. OPERA's reported associations (.ppa): exposures identified by their probe IDs
    rows = []
    for pre in prefixes:
        for f in sorted(glob.glob(pre + '_*_expos_assoc.ppa')):
            d = read_opera_table(f)
            ppa_c = [c for c in d.columns if PPA_RE.match(c)]
            hei_c = [c for c in d.columns if HEIDI_RE.match(c)]
            if len(ppa_c) != 1 or len(hei_c) != 1:
                refuse(f"{f}: expected one PPA(...) and one p_HEIDI(...) column, found {d.columns.tolist()}", code=1)
            ids = sorted([c for c in d.columns if re.match(r'^Expo\d+_ID$', c)], key=lambda c: int(c[4:-3]))
            for _, r in d.iterrows():
                probes = [r[c] for c in ids]
                info = [ds_of(p) for p in probes]
                if any(i[0] is None for i in info):
                    refuse(f"{f}: probe {probes} is not in the probe maps of the exposures", code=1)
                rows.append({'chr': r['Chr'], 'gwas_snp': r.get('GWAS_SNP', pd.NA), 'gwas_bp': r.get('GWAS_bp', pd.NA),
                             'n_exposures': len(probes),
                             'gene': ';'.join(i[2] for i in info), 'qtl_type': ';'.join(i[1] for i in info),
                             'dataset': ';'.join(i[0] for i in info), 'probe_ids': ';'.join(probes),
                             'probe_bp': ';'.join(str(r[c.replace('_ID', '_bp')]) for c in ids),
                             'ppa': float(r[ppa_c[0]]),
                             'p_heidi': float(r[hei_c[0]]) if pd.notna(r[hei_c[0]]) else float('nan'),
                             'source': os.path.basename(f)})
    assoc = pd.DataFrame(rows, columns=['chr', 'gwas_snp', 'gwas_bp', 'n_exposures', 'gene', 'qtl_type', 'dataset',
                                        'probe_ids', 'probe_bp', 'ppa', 'p_heidi', 'source'])
    assoc['reported_by_opera'] = True
    assoc['thresholds'] = f"PPA >= {thresh_ppa} and p_HEIDI >= {thresh_heidi} (OPERA --thresh-ppa / --thresh-heidi)"
    assoc.to_csv(out + '.opera.tsv', sep='\t', index=False, na_rep='NA')

    # 2. every combination's PPA (_combo.res): Expo<j> is the j-th exposure of --besd-flist
    crow = []
    for pre in prefixes:
        f = pre + '_combo.res'
        d = read_opera_table(f)
        ids = [f'Expo{j}_ID' for j in range(1, n_exp + 1)]
        miss = [c for c in ids if c not in d.columns]
        if miss:
            refuse(f"{f}: no {', '.join(miss)}: the file does not have the {n_exp} exposures of --besd-flist", code=1)
        ppa_c = [c for c in d.columns if PPA_RE.match(c) or c == 'PPA(0)']
        for _, r in d.iterrows():
            for c in ppa_c:
                if c == 'PPA(0)':
                    combo = []
                else:
                    combo = [int(x) for x in PPA_RE.match(c).group(1).split(',')]
                hc = 'p_HEIDI(' + ','.join(map(str, combo)) + ')' if combo else None
                probes = [r[f'Expo{j}_ID'] for j in combo]
                crow.append({'chr': r['Chr'], 'gwas_snp': r.get('GWAS_SNP', pd.NA), 'gwas_bp': r.get('GWAS_bp', pd.NA),
                             'combination': c, 'n_exposures': len(combo),
                             'dataset': ';'.join(ex['dataset'].iloc[j - 1] for j in combo) if combo else 'none',
                             'qtl_type': ';'.join(ex['qtl_type'].iloc[j - 1] for j in combo) if combo else 'none',
                             'gene': ';'.join(str(ds_of(p)[2]) for p in probes) if combo else 'none',
                             'probe_ids': ';'.join(str(p) for p in probes),
                             'ppa': float(r[c]) if pd.notna(r[c]) else float('nan'),
                             'p_heidi': float(r[hc]) if hc and hc in d.columns and pd.notna(r[hc]) else float('nan')})
    pd.DataFrame(crow, columns=['chr', 'gwas_snp', 'gwas_bp', 'combination', 'n_exposures', 'dataset', 'qtl_type', 'gene',
                                'probe_ids', 'ppa', 'p_heidi']).to_csv(out + '.opera.combo.tsv', sep='\t', index=False, na_rep='NA')

    # 3. pairwise SMR + HEIDI (.smr), with the dataset of each probe
    sm = []
    for pre in prefixes:
        f = pre + '.smr'
        if os.path.exists(f):
            d = read_opera_table(f)
            if len(d):
                info = d['probeID'].map(ds_of)
                d.insert(0, 'dataset', [i[0] for i in info])
                d.insert(1, 'qtl_type', [i[1] for i in info])
                d.insert(2, 'gene', [i[2] for i in info])
                sm.append(d)
    smr = pd.concat(sm, ignore_index=True) if sm else pd.DataFrame(columns=['dataset', 'qtl_type', 'gene', 'probeID', 'p_SMR', 'p_HEIDI'])
    if len(smr):
        smr = smr.rename(columns={'p_SMR': 'smr_p', 'b_SMR': 'smr_beta', 'se_SMR': 'smr_se'})
    smr.to_csv(out + '.opera.smr.tsv', sep='\t', index=False, na_rep='NA')

    # 4. stage-1 priors and OPERA's own FDR / FPR estimates
    pri = parse_pi(pi) + parse_var(var)
    for pre, lg in zip(prefixes, logs or [None] * len(prefixes)):
        pri += log_rates(lg, pre)
    pd.DataFrame(pri, columns=['parameter', 'index', 'pattern', 'mean', 'sd']).to_csv(out + '.opera.priors.tsv', sep='\t', index=False, na_rep='NA')
    ex[['dataset', 'qtl_type', 'besd_prefix']].assign(exposure_index=range(1, n_exp + 1)).to_csv(
        out + '.opera.exposures.tsv', sep='\t', index=False)
    print(f"parse: {len(assoc)} associations reported by OPERA, {len(crow)} combination rows, {len(smr)} SMR rows -> {out}.opera.*")


def parse(args):
    ex = read_exposures(args.exposures)
    for f in (args.pi, args.var):
        if not os.path.exists(f):
            refuse(f"stage-1 file not found: {f}")
    for p in args.prefix:
        if not os.path.exists(p + '_combo.res'):
            refuse(f"{p}_combo.res not found: stage 2 must run with --print-combo-ppa-res")
    if args.log and len(args.log) != len(args.prefix):
        refuse("--log: one stage-2 log per --prefix, in the same order")
    do_parse(ex, args.prefix, args.pi, args.var, args.log, args.out, args.thresh_ppa, args.thresh_heidi)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('make-ma')
    s.add_argument('--gwas', required=True)
    s.add_argument('--bim', nargs='+', required=True)
    s.add_argument('--out', required=True)
    s.add_argument('--n', type=float)
    s.add_argument('--log')
    for k in GWAS_COLS:
        s.add_argument(f'--{k}-col', dest=f'{k}_col')
    s = sub.add_parser('make-query')
    s.add_argument('--qtl', required=True)
    s.add_argument('--dataset')
    s.add_argument('--qtl-type')
    s.add_argument('--bim', nargs='+', required=True)
    s.add_argument('--gene-pos')
    s.add_argument('--out', required=True)
    s.add_argument('--probe-map', required=True)
    s.add_argument('--log')
    s = sub.add_parser('make-besd')
    s.add_argument('--query', required=True)
    s.add_argument('--out', required=True)
    s.add_argument('--opera')
    s.add_argument('--log')
    for name in ('run', 'parse'):
        s = sub.add_parser(name)
        s.add_argument('--exposures', required=True, help='TSV: besd_prefix, dataset, qtl_type, probe_map (in --besd-flist order)')
        s.add_argument('--out', required=True)
        s.add_argument('--thresh-ppa', type=float, default=0.9)
        s.add_argument('--thresh-heidi', type=float, default=0.01)
        if name == 'run':
            s.add_argument('--gwas-ma', required=True)
            s.add_argument('--bfile')
            s.add_argument('--mbfile')
            s.add_argument('--opera')
            s.add_argument('--threads', type=int, default=1)
            s.add_argument('--chr', nargs='+')
            s.add_argument('--gwas-loci')
            s.add_argument('--sample-overlap', action='store_true')
            s.add_argument('--prior-pi-file')
            s.add_argument('--prior-var-file')
        else:
            s.add_argument('--prefix', nargs='+', required=True)
            s.add_argument('--pi', required=True)
            s.add_argument('--var', required=True)
            s.add_argument('--log', nargs='+', help='the stage-2 log of each --prefix (OPERA prints its FDR / FPR there)')
    args = ap.parse_args()
    {'make-ma': make_ma, 'make-query': make_query, 'make-besd': make_besd, 'run': run, 'parse': parse}[args.cmd](args)


if __name__ == '__main__':
    main()
