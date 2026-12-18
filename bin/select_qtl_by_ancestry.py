#!/usr/bin/env python3
"""Pick the QTL datasets that match one GWAS ancestry stratum (SELECT_QTL_BY_ANCESTRY).

  select_qtl_by_ancestry.py --stratum AFR --config curated_qtl_sources.yml --available available.tsv \
      --out AFR.selected_qtl_datasets.tsv [--unmatched fail|skip]

--available: the QTL datasets of this run, one row each, TSV with columns dataset, qtl_type and, optionally,
ancestry (the ancestry the QTL study itself was done in, from the QTL samplesheet's ancestry column).

A dataset is selected for the stratum when
  1. the config's pooling_strategy entry of the stratum's QTL group lists it: primary / public_primary give
     role "primary", secondary / public_secondary give role "secondary"; or
  2. its declared ancestry (the samplesheet's column) equals the stratum or its QTL group: role "declared_ancestry".
The stratum's QTL group is the stratum itself when pooling_strategy has an entry of that name, else
stratum_qtl_group[stratum] from the config. Other pooling_strategy keys (api_databases, fine_mapping,
dbgap_if_needed, pharmacogenomics, note) name resources that are not QTL tables of this run and are not read.

Output: TSV stratum, qtl_group, dataset, qtl_type, role, source; one row per selected dataset.
When nothing is selected (no group for the stratum, or none of its datasets in this run):
  --unmatched fail (default): exit 2 with what is missing; no file is written.
  --unmatched skip: a header-only file and a line on stderr; the stratum then gets no ancestry-matched test.
A multi-ancestry GWAS (meta-analysis / POOLED) is not given to this script: it has no ancestry to match.
Tested by tests/test_select_qtl_by_ancestry.py.
"""
import argparse
import sys

import pandas as pd
import yaml

PRIMARY_KEYS = ('primary', 'public_primary')
SECONDARY_KEYS = ('secondary', 'public_secondary')
COLUMNS = ['stratum', 'qtl_group', 'dataset', 'qtl_type', 'role', 'source']


def refuse(msg, code=2):
    print(f"REFUSED: {msg}", file=sys.stderr)
    sys.exit(code)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--stratum', required=True)
    ap.add_argument('--config', required=True)
    ap.add_argument('--available', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--unmatched', choices=['fail', 'skip'], default='fail')
    a = ap.parse_args()

    with open(a.config) as fh:
        cfg = yaml.safe_load(fh) or {}
    strategy = cfg.get('pooling_strategy') or {}
    groups = cfg.get('stratum_qtl_group') or {}
    av = pd.read_csv(a.available, sep='\t', dtype=str)
    need = [c for c in ('dataset', 'qtl_type') if c not in av.columns]
    if need:
        refuse(f"{a.available}: no {' / '.join(need)} column")
    if av['dataset'].duplicated().any():
        refuse(f"{a.available}: dataset names repeat ({', '.join(sorted(av.loc[av['dataset'].duplicated(), 'dataset']))}); "
               "each QTL dataset needs its own name")
    if 'ancestry' not in av.columns:
        av['ancestry'] = pd.NA

    s = a.stratum
    group = s if s in strategy and isinstance(strategy[s], dict) else groups.get(s)
    entry = strategy.get(group) if group else None
    if group and not isinstance(entry, dict):
        refuse(f"{a.config}: stratum_qtl_group maps {s} to {group}, which has no pooling_strategy entry")

    rows = []
    seen = set()

    def add(ds, role, source):
        hit = av[av['dataset'] == ds]
        if len(hit) and ds not in seen:
            seen.add(ds)
            rows.append({'stratum': s, 'qtl_group': group or 'NA', 'dataset': ds, 'qtl_type': hit['qtl_type'].iloc[0],
                         'role': role, 'source': source})

    listed = []
    if entry:
        for keys, role in ((PRIMARY_KEYS, 'primary'), (SECONDARY_KEYS, 'secondary')):
            for k in keys:
                for ds in entry.get(k) or []:
                    listed.append(ds)
                    add(ds, role, f'pooling_strategy.{group}.{k}')
    targets = {s} | ({group} if group else set())
    for _, r in av.iterrows():
        if pd.notna(r['ancestry']) and str(r['ancestry']) in targets:
            add(r['dataset'], 'declared_ancestry', 'QTL samplesheet ancestry column')

    out = pd.DataFrame(rows, columns=COLUMNS)
    if len(out) == 0:
        why = (f"stratum {s}: " +
               (f"pooling_strategy has no entry for it and stratum_qtl_group does not map it" if not group else
                f"none of the datasets its QTL group {group} lists ({', '.join(listed) or 'none'}) is in this run "
                f"({', '.join(av['dataset'])})") +
               f", and no QTL dataset of this run declares ancestry {' or '.join(sorted(targets))}")
        if a.unmatched == 'fail':
            refuse(why + ". Add the stratum to stratum_qtl_group (or pooling_strategy) in the QTL config, give the QTL "
                   "samplesheet an ancestry column, or set --qtl_unmatched_stratum skip to leave the stratum out of the "
                   "ancestry-matched tests")
        print(f"NOTE: {why}; the stratum is left out of the ancestry-matched QTL tests (--unmatched skip)", file=sys.stderr)
    out.to_csv(a.out, sep='\t', index=False)
    print(f"{s}: {len(out)} QTL dataset(s) selected" + (f" (group {group})" if group else '') +
          (': ' + ', '.join(f"{d} ({r})" for d, r in zip(out['dataset'], out['role'])) if len(out) else ''))


if __name__ == '__main__':
    main()
