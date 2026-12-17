#!/usr/bin/env Rscript
# ============================================================================
# simstudy/chain/make_grid.R: the cell grid (grid.tsv) of a design
# ============================================================================
#   Rscript simstudy/chain/make_grid.R --preset stage1 --out <run>/grid.tsv
#   Rscript simstudy/chain/make_grid.R --design my_design.tsv --out grid.tsv --seed 7
#   Rscript simstudy/chain/make_grid.R --preset stage1 --list          # counts only, writes nothing
# A design (chain/designs/<preset>.tsv; the keys are explained in chain/chain_lib.R and chain/README.md) says how the
# study is rescaled and which cells are picked. The grid is built from
#   lib/grid_factors.tsv     the centre and the steps of every factor
#   chain/interactions.tsv   pairs of factors with the steps to cross, tagged stage1 / stage2
#   chain/specials.tsv       special cells (controls, planted faults, the FELIX design), tagged stage1 / stage2
# in this order: centre, one factor at a time, interactions, special cells. Cells are numbered c00001.. in that order
# and the number seeds the cell, so the same design and seed always give the same grid. Exit 1 on any invalid cell.
# ============================================================================
SS_ROOT <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1])), ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(SS_ROOT, "chain", "chain_lib.R"))
suppressPackageStartupMessages(library(optparse))
opt <- ss_parse_args(list(
    make_option("--preset", type = "character", default = NA, help = paste0("a design shipped in chain/designs/: ", paste(ch_presets(), collapse = ", "))),
    make_option("--design", type = "character", default = NA, help = "instead of --preset: a design file (key, value)"),
    make_option("--out", type = "character", default = NA, help = "the grid file to write"),
    make_option("--seed", type = "integer", default = NA, help = "run seed (default: the design's set.seed, else lib/grid_factors.tsv)"),
    make_option("--interactions", type = "character", default = file.path(CH_DIR, "interactions.tsv"), help = "the interaction list [chain/interactions.tsv]"),
    make_option("--specials", type = "character", default = file.path(CH_DIR, "specials.tsv"), help = "the special cells [chain/specials.tsv]"),
    make_option("--list", action = "store_true", default = FALSE, help = "print the cell counts and the task counts; write nothing")),
    "Build the cell grid of a design: centre, one factor at a time, listed interactions, special cells.")
if (is.na(opt$preset) == is.na(opt$design)) ss_stop("give exactly one of --preset and --design (see --help)")
if (!opt$list && is.na(opt$out)) ss_stop("missing required option: --out (or --list)")
design <- ch_read_design(if (!is.na(opt$design)) opt$design else ch_design_path(opt$preset))
g <- ch_make_grid(design, opt$seed, opt$interactions, opt$specials)
n_dup <- attr(g, "n_duplicates_dropped")
blocks <- sum(as.integer(g$n_blocks))
ss_log(sprintf("%s: %d cells (%s)%s; %d datasets (cell x block), %d replicates", basename(design$path), nrow(g),
               paste(names(table(g$design)), table(g$design), sep = " ", collapse = ", "),
               if (n_dup) sprintf("; %d repeated cell(s) dropped", n_dup) else "", blocks, sum(as.integer(g$n_blocks) * as.integer(g$reps_per_block))))
if (opt$list) {
    cat(sprintf("design\t%s\ncells\t%d\n", basename(design$path), nrow(g)))
    for (d in SS_GRID_DESIGNS) cat(sprintf("cells_%s\t%d\n", d, sum(g$design == d)))
    cat(sprintf("blocks\t%d\narray_tasks_all_stages\t%d\n", blocks, blocks * (2L + length(CH_ANALYSE_GROUPS))))
    quit(status = 0)
}
ss_fwrite(g, opt$out)
invisible(ss_read_grid(opt$out))                      # what was written is read back and validated
ss_log("wrote ", opt$out)
