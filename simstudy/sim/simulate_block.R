#!/usr/bin/env Rscript
# ============================================================================
# simstudy/sim/simulate_block.R: simulate the dataset of one grid cell x one replicate block
# ============================================================================
#   Rscript simstudy/sim/simulate_block.R --grid <run>/grid.tsv --cell_id c00012 --block 3 --out_dir <run>/data/c00012/b003
#   Rscript simstudy/sim/simulate_block.R --grid <run>/grid.tsv --cell_id c00012 --block 3 --run_dir <run>
# --out_dir is the DATASET folder (INTERFACES.md section 1); --run_dir derives it (<run>/data/<cell_id>/b<BBB>).
# simulate_cell.R is the same program under the option names --cell, --rep-block, --out.
# Writes the folder and its _DONE marker last; a finished folder is left alone unless --force. The dataset is a pure
# function of (grid row, block, the options below): simulating it again gives the same bytes.
# Exit status: 0 done (or already done), 1 any error (message on stderr).
# ============================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
SS_ROOT <- normalizePath(file.path(here, ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(here, "sim_lib.R"))
suppressPackageStartupMessages(library(optparse))
# the second set of option names (simulate_cell.R): --cell = --cell_id, --rep-block = --block, --out = --out_dir
argv <- commandArgs(TRUE); alias <- c("--cell" = "--cell_id", "--rep-block" = "--block", "--rep_block" = "--block", "--out" = "--out_dir")
for (a in names(alias)) argv <- sub(paste0("^", a, "(=|$)"), paste0(alias[[a]], "\\1"), argv)
opt <- ss_parse_args(list(
    make_option("--grid", type = "character", help = "the grid table (grid.tsv)"),
    make_option("--cell_id", type = "character", help = "cell id, e.g. c00012 (also --cell)"),
    make_option("--block", type = "integer", help = "replicate block, 1..n_blocks (also --rep-block)"),
    make_option("--out_dir", type = "character", default = NA, help = "the dataset folder to write (also --out)"),
    make_option("--run_dir", type = "character", default = NA, help = "instead of --out_dir: the run directory; the dataset goes to <run_dir>/data/<cell_id>/b<BBB>"),
    make_option("--gen_admix", type = "double", default = 10, help = "generations since admixture: mean local-ancestry tract 1 / gen_admix Morgans [%default]"),
    make_option("--delayed_entry", type = "double", default = 0, help = "share of people with delayed entry (left truncation); adds tte_entry__r<NNN> columns [%default]"),
    make_option("--estimate_kinship", action = "store_true", default = FALSE, help = "also write kinship_est.tsv: kinship estimated from the simulated background variants"),
    make_option("--kinship_est_min", type = "double", default = 0.04, help = "smallest estimated kinship kept in kinship_est.tsv [%default]"),
    make_option("--chr_morgans", type = "double", default = 1.5, help = "genetic length of every chromosome [%default]"),
    make_option("--tte_shape", type = "double", default = 1.2, help = "Weibull shape of the baseline hazard [%default]"),
    make_option("--mrd_exact_zero", type = "double", default = 0.5, help = "mrd: share of the negatives that are exactly 0 (the others are in (0, 0.01)) [%default]"),
    make_option("--mrd_tail_share", type = "double", default = 0.02, help = "mrd: share of the positives with an extreme value [%default]"),
    make_option("--af_min", type = "double", default = 1e-4, help = "allele frequencies are kept inside [af_min, 1 - af_min] [%default]"),
    make_option("--chunk_variants", type = "integer", default = 256L, help = "variants drawn and written at a time; memory is about 150 bytes x people x this. The draws are laid out per chunk, so another value gives another (equally valid) dataset [%default]"),
    make_option("--visit_unit_months", type = "double", default = 48, help = "the time unit (the median follow-up) in months: places the scheduled visits of the grid factor visit_detection [%default]"),
    make_option("--marginal_n", type = "double", default = 2e5, help = "people in the large draw behind truth.tsv's beta_marginal (binary and tte), computed once per cell and cached in the folder above the dataset [%default]"),
    make_option("--force", action = "store_true", default = FALSE, help = "simulate again even when the dataset is already finished")),
    "Simulate one dataset (admixed genotypes with local ancestry, families, four traits) for one grid cell and replicate block.\nThe model: simstudy/sim/README.md. The format: simstudy/INTERFACES.md section 1.",
    required = c("grid", "cell_id", "block"), args = argv)
if (is.na(opt$out_dir) == is.na(opt$run_dir)) ss_stop("give exactly one of --out_dir (the dataset folder) and --run_dir (see --help)")
grid <- ss_read_grid(opt$grid)
row <- which(grid$cell_id == opt$cell_id); if (length(row) != 1L) ss_stop("cell '", opt$cell_id, "' is not in ", opt$grid)
out_dir <- if (!is.na(opt$run_dir)) ss_data_dir(opt$run_dir, opt$cell_id, opt$block) else opt$out_dir
if (is.na(opt$run_dir) && (file.exists(file.path(out_dir, "grid.tsv")) || dir.exists(file.path(out_dir, "data")))) {
    ss_warn("--out_dir ", out_dir, " looks like a run directory (it has grid.tsv or data/): writing the dataset to its data/<cell_id>/b<BBB> folder; use --run_dir to say so")
    out_dir <- ss_data_dir(out_dir, opt$cell_id, opt$block)
}
ss_simulate_block(grid[row], opt$block, out_dir, gen_admix = opt$gen_admix, delayed_entry = opt$delayed_entry, estimate_kinship = opt$estimate_kinship,
                  kinship_est_min = opt$kinship_est_min, chr_morgans = opt$chr_morgans, tte_shape = opt$tte_shape, mrd_exact_zero = opt$mrd_exact_zero,
                  mrd_tail_share = opt$mrd_tail_share, af_min = opt$af_min, chunk_variants = opt$chunk_variants, visit_unit_months = opt$visit_unit_months, marginal_n = opt$marginal_n, force = opt$force)
