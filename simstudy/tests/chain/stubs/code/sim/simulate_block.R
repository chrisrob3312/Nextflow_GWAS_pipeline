#!/usr/bin/env Rscript
# TEST STUB of simstudy/sim/simulate_block.R (tests/chain only): honours the contract's command line and writes the toy
# fixture dataset of tests/fixture.R with the cell's n, K, variant counts and replicates. Not a simulator.
# SS_STUB_FAIL_SIM=<cell>.<block tag> makes that task fail (the tests' planted failure).
SS_ROOT <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1])), ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(SS_ROOT, "tests", "fixture.R"))
suppressPackageStartupMessages(library(optparse))
opt <- ss_parse_args(list(make_option("--grid", type = "character"), make_option("--cell_id", type = "character"), make_option("--block", type = "integer"),
                          make_option("--out_dir", type = "character")), "TEST STUB simulator", required = c("grid", "cell_id", "block", "out_dir"))
g <- ss_read_grid(opt$grid); i <- match(opt$cell_id, g$cell_id); if (is.na(i)) ss_stop("cell not in grid")
if (identical(Sys.getenv("SS_STUB_FAIL_SIM"), paste(opt$cell_id, ss_block_tag(opt$block), sep = "."))) ss_stop("planted failure (SS_STUB_FAIL_SIM)")
ss_make_fixture(opt$out_dir, n = min(g$n[i], 80L), K = g$k_anc[i], m_bg = min(g$m_bg[i], 12L), m_null = min(g$m_null[i], 10L), n_causal = 3L, reps = g$reps_per_block[i],
                seed = ss_seed(g$seed[i], i, opt$block, 1L), cell_id = opt$cell_id, block = opt$block)
