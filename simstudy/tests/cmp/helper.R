# simstudy/tests/cmp/helper.R: what the comparator / meta tests share (sourced by each test script; not a test itself)
#   ok(cond, what), throws(expr), skip(what, why), finish(); SS_ROOT; the lib, the fixture and comparators/common.R loaded.
# A test script prints one line per check and "N passed, M failed, S skipped"; exit 1 when any check failed.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
argv <- commandArgs(TRUE)
if (any(argv %in% c("-h", "--help"))) { cat(TEST_HELP, "\n  no options; exit 1 on any failure. Skipped checks (a program that is not installed) are counted and named.\n"); quit(status = 0) }
if (length(argv)) { message("ERROR: unexpected argument(s): ", paste(argv, collapse = " ")); quit(status = 2) }
SS_ROOT <- normalizePath(file.path(here, "..", ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(SS_ROOT, "tests", "fixture.R"))
sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())
npass <- 0L; nfail <- 0L; nskip <- 0L
ok <- function(cond, what) { if (isTRUE(cond)) { npass <<- npass + 1L; cat("ok    ", what, "\n") } else { nfail <<- nfail + 1L; cat("FAIL  ", what, "\n") } }
skip <- function(what, why) { nskip <<- nskip + 1L; cat("skip  ", what, " (", why, ")\n", sep = "") }
throws <- function(expr) inherits(tryCatch({ suppressWarnings(suppressMessages(expr)); NULL }, error = function(e) e), "error")
quiet <- function(expr) suppressMessages(expr)
load_cmp <- function(...) for (n in c(...)) sys.source(file.path(SS_ROOT, "comparators", paste0(n, ".R")), envir = globalenv())
tmp <- tempfile("ss_test_cmp_"); dir.create(tmp)
finish <- function() { unlink(tmp, recursive = TRUE); cat(sprintf("\n%d passed, %d failed, %d skipped\n", npass, nfail, nskip)); quit(status = if (nfail) 1L else 0L) }
near <- function(a, b, tol = 1e-8) isTRUE(all(abs(a - b) <= tol * (1 + abs(b))))
