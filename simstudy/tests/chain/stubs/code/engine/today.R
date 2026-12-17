# TEST STUB of simstudy/engine/today.R (tests/chain only)
ss_engine_today <- function(ds, trait, mode, args) { if (!exists("ss_engine", mode = "function")) sys.source(file.path(SS_ROOT, "engine", "engine.R"), envir = globalenv()); args$pooling <- "la"; ss_engine(ds, trait, mode, args) }
