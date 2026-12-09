#!/usr/bin/env python3
"""QTL tables for colocalization: standardise one dataset, or stack the datasets of one QTL type.

Called by modules/local/prepare_qtl_data (PREPARE_QTL_DATA, POOL_QTL_DATASETS); tested by
tests/test_prepare_qtl_data.sh.

  prepare_qtl_data.py standardize --name NAME --type TYPE --input FILE --output OUT.tsv.gz
  prepare_qtl_data.py stack --type TYPE --names N1 N2 ... --inputs F1 F2 ... --output OUT.tsv.gz --stats OUT.json

9 Dec 2026 (post-GWAS audit at bbe6e00):
  - the gene column is written as `gene`, the name bin/run_colocalization.R and bin/harmonize_qtl.R
    use (it was renamed to gene_id, so run_colocalization.R found no gene and tested nothing);
  - a table without gene / beta / se, or without a variant ID or chr + pos, is refused (exit 2) instead
    of a "Warning: Missing columns" and a table no later step can use; an empty table is refused too;
  - `stack` keeps every row of every dataset, labelled in the `dataset` column. It used to keep, per
    (variant, gene), only the row with the smallest p across studies, so one gene's "QTL" mixed
    effects from different studies (different samples, tissues and allele codings) variant by variant.
    Each dataset is now tested on its own by run_colocalization.R. An unreadable input stops the run
    (it was skipped with a warning).
"""
import argparse
import json
import sys

import pandas as pd

# target name first in every list, so a column already named right is kept
COL_MAPPING = {
    'variant_id': ['variant_id', 'SNP', 'rsid', 'variant', 'snp_id', 'MarkerName'],
    'chr': ['chr', 'CHR', 'chromosome', 'chrom', '#CHROM'],
    'pos': ['pos', 'POS', 'position', 'BP', 'bp'],
    'ref': ['ref', 'REF', 'A2', 'other_allele'],
    'alt': ['alt', 'ALT', 'A1', 'effect_allele'],          # alt = the effect allele
    'gene': ['gene', 'gene_id', 'GENE', 'phenotype_id', 'molecular_trait_id'],
    'gene_name': ['gene_name', 'gene_symbol', 'SYMBOL'],
    'beta': ['beta', 'BETA', 'effect', 'slope'],
    'se': ['se', 'SE', 'stderr', 'beta_se', 'slope_se'],
    'pvalue': ['pvalue', 'P', 'p_value', 'pval', 'p.value', 'pval_nominal'],
    'maf': ['maf', 'MAF', 'af', 'eaf'],
    'n': ['n', 'N', 'n_samples', 'sample_size'],
}


def refuse(msg, code=2):
    print(f"REFUSED: {msg}", file=sys.stderr)
    sys.exit(code)


def read_table(path):
    return pd.read_csv(path, sep='\t', compression='gzip' if str(path).endswith('.gz') else None, low_memory=False)


def standardize(args):
    df = read_table(args.input)
    rename = {}
    for new, olds in COL_MAPPING.items():
        for old in olds:
            if old in df.columns:
                if old != new:
                    rename[old] = new
                break
    df = df.rename(columns=rename)
    missing = [c for c in ('gene', 'beta', 'se') if c not in df.columns]
    if missing:
        refuse(f"{args.input} ({args.name}): no {' / '.join(missing)} column; looked for "
               + "; ".join('|'.join(COL_MAPPING[c]) for c in missing) + f"; it has: {', '.join(map(str, df.columns[:20]))}")
    if 'variant_id' not in df.columns:
        if not {'chr', 'pos'} <= set(df.columns):
            refuse(f"{args.input} ({args.name}): neither a variant ID column nor chr + pos; its variants cannot be matched to the GWAS")
        parts = [df['chr'].astype(str).str.replace('^chr', '', regex=True), df['pos'].astype(str)]
        parts += [df[c].astype(str) for c in ('ref', 'alt') if c in df.columns]
        df['variant_id'] = parts[0].str.cat(parts[1:], sep=':')
    if len(df) == 0:
        refuse(f"{args.input} ({args.name}): no rows")
    if 'dataset' in df.columns:
        df = df.rename(columns={'dataset': 'dataset_in_file'})
    df['qtl_type'] = args.type
    df['dataset'] = args.name
    if not {'chr', 'pos', 'ref', 'alt'} <= set(df.columns):
        print(f"NOTE: {args.name} has no chr / pos / ref / alt: colocalization matches it to the GWAS on the variant ID "
              "only, without an allele check", file=sys.stderr)
    df.to_csv(args.output, sep='\t', index=False, compression='gzip')
    print(f"Standardized {len(df)} QTL records for {args.name} ({df['gene'].nunique()} genes)")


def stack(args):
    if len(args.names) != len(args.inputs):
        refuse(f"--names has {len(args.names)} entries, --inputs {len(args.inputs)}")
    frames, stats = [], {'type': args.type, 'datasets': [], 'total_records': 0,
                         'note': 'not pooled: each dataset keeps its own rows (column dataset) and is tested on its own'}
    for name, f in zip(args.names, args.inputs):
        try:
            df = read_table(f)
        except Exception as e:  # an unreadable dataset stops the run, it is not skipped
            refuse(f"cannot read {f} ({name}): {e}", code=1)
        df['dataset'] = name
        dup = int(df.duplicated(subset=[c for c in ('variant_id', 'gene') if c in df.columns]).sum()) if 'gene' in df.columns else 0
        stats['datasets'].append({'name': name, 'records': len(df),
                                  'genes': int(df['gene'].nunique()) if 'gene' in df.columns else 0,
                                  'duplicate_variant_gene_rows': dup})
        if dup:
            print(f"NOTE: {name}: {dup} repeated (variant, gene) rows; colocalization drops every copy of such a variant "
                  "for that gene and counts it (n_duplicate_dropped)", file=sys.stderr)
        frames.append(df)
    out = pd.concat(frames, ignore_index=True)
    if len(out) == 0:
        refuse(f"no QTL rows for type {args.type} in {', '.join(args.inputs)}")
    stats['total_records'] = len(out)
    stats['unique_genes'] = int(out['gene'].nunique()) if 'gene' in out.columns else 0
    out.to_csv(args.output, sep='\t', index=False, compression='gzip')
    with open(args.stats, 'w') as fh:
        json.dump(stats, fh, indent=2)
    print(f"Stacked {len(out)} QTL records of type {args.type} from {len(frames)} dataset(s), not pooled: "
          + ", ".join(f"{d['name']} ({d['records']})" for d in stats['datasets']))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('standardize')
    s.add_argument('--name', required=True)
    s.add_argument('--type', required=True)
    s.add_argument('--input', required=True)
    s.add_argument('--output', required=True)
    k = sub.add_parser('stack')
    k.add_argument('--type', required=True)
    k.add_argument('--names', nargs='+', required=True)
    k.add_argument('--inputs', nargs='+', required=True)
    k.add_argument('--output', required=True)
    k.add_argument('--stats', required=True)
    args = ap.parse_args()
    standardize(args) if args.cmd == 'standardize' else stack(args)


if __name__ == '__main__':
    main()
