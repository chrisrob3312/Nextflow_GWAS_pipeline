# simstudy/report: summaries, plots and the write-up

Three scripts, run in this order on a run directory (INTERFACES.md sections 4 and 6). Each answers `--help`.

```
Rscript simstudy/report/summarise.R --run_dir <run> [--workers N]     # result tables -> <run>/summary/
Rscript simstudy/report/plots.R     --run_dir <run>                   # summary tables -> <run>/plots/*.png + .pdf
Rscript simstudy/report/report.R    --run_dir <run>                   # -> <run>/report/REPORT.md (+ .html with pandoc)
```

- `plots.R --kinds ladder` draws the correction ladder (`ladder__<trait>__<mode>__<factor>`): every rung as a coloured line
  against the factor that creates its situation. Labels come from `lib/rungs.tsv` when it exists (`--rungs none` uses the
  method-id words; `--rungs <file>` another table, e.g. `tests/rungs_fixture.tsv`); colours are fixed in rung order, add-ons dashed.
- `summarise.R --cell_id c00012` summarises one cell (an array task); `--merge_only` then builds the study tables.
  A cell is summarised again only when its result tables or the rules file are newer than its summary.
- Memory: one chunk of one result table at a time (`--chunk_rows`); a cell is kept as counts and a histogram of
  -log10 p, never as rows.
- `pass_rules.tsv`: the pass rules, with the source of every default (`SPEC v3` section, `INTERFACES`, or `OURS`).
  Fixed before results: its md5 and whether it is older than the first result table go to `summary_info.tsv` and
  into the write-up.
- `controls.tsv`: which cells are the clean control and which the planted fault of each feature, as selectors on
  grid factors (`fam_share=0;maf>=0.05`), so they follow whatever grid the chain builds.
- `report_lib.R`: the functions behind all three scripts; its header lists every table written.

Tables beyond the eight of the contract: `calibration.tsv` (type I with replicate-aware intervals and a flag),
`power_matched.tsv` (power at each method's own empirical critical value), `paired.tsv` (difference in -log10 p from
the base version), `cutoff.tsv`, `cutoff_check.tsv`, `reduction.tsv`, `fault.tsv`, `pooled_type1.tsv`,
`scoreboard.tsv` (with the read-outs below beside each tile), `choice.tsv`, `verdict.tsv`, `memory.tsv`, `notes.tsv`, `hist.tsv.gz`,
and the read-outs of the 17 Dec literature review: `direction.tsv` (sign-error rate and directional power), `power_pattern.tsv`
(power on shared vs focal, ancestry-specific effects, and per background), `claims.tsv` (the level-2 false-claim rate of
"variant, then which background"), plus `effect_truth.tsv` (whether effects were scored against `beta_marginal` or `beta`).

A scoreboard tile is FAIL only when its interval excludes the nominal rate and null tests x alpha is at least
`type1.fail_min_expected` (20); otherwise it is `too_few_nulls`.

Tests (synthetic result tables with known type I error, power and inflation; about 4 minutes):

```
Rscript simstudy/report/tests/test_report.R
```

`tests/synth.R rp_make_synth(run_dir)` writes that synthetic run; figures made from it show made-up numbers.
