#!/usr/bin/env Rscript
# simstudy/sim/simulate_cell.R: the same program as simulate_block.R (which documents every option), kept under this
# name for callers that say   Rscript simstudy/sim/simulate_cell.R --grid <tsv> --cell <id> --rep-block <i> --out <dir>
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
source(file.path(here, "simulate_block.R"))
