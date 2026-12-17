#!/usr/bin/env Rscript
# simstudy/tests/test_lib.R: unit tests of simstudy/lib/ (the shared helpers and the contract validators)
#   Rscript simstudy/tests/test_lib.R [--help]
# Prints one line per check and "N passed, M failed"; exits 1 when any check failed.
argv <- commandArgs(TRUE)
if (any(argv %in% c("-h", "--help"))) { cat("Rscript simstudy/tests/test_lib.R\n  unit tests of simstudy/lib/; no options; exit 1 on any failure\n"); quit(status = 0) }
if (length(argv)) { message("ERROR: unexpected argument(s): ", paste(argv, collapse = " ")); quit(status = 2) }
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
SS_ROOT <- normalizePath(file.path(here, ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(here, "fixture.R"))
npass <- 0L; nfail <- 0L
ok <- function(cond, what) { if (isTRUE(cond)) { npass <<- npass + 1L; cat("ok    ", what, "\n") } else { nfail <<- nfail + 1L; cat("FAIL  ", what, "\n") } }
throws <- function(expr) inherits(tryCatch({ suppressMessages(expr); NULL }, error = function(e) e), "error")
tmp <- tempfile("ss_test_lib_"); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE))

# --- constants, small helpers ---
ok(all(SS_TRAITS[c("quant", "mrd")] == "quantitative"), "MRD is a quantitative trait, not a trait type")
ok(identical(ss_failed("a\tb\nc"), "failed:a b c") && grepl(SS_STATUS_REGEX, ss_failed("x")), "ss_failed() cleans the reason")
ok(all(grepl(SS_TEST_REGEX, c("total", "shared", "anc1", "anc7", "joint", "acat", "het", "re2", "mega_joint", "mega_re2", "*"))) && !grepl(SS_TEST_REGEX, "anc8") && !grepl(SS_TEST_REGEX, "wald"), "test-name vocabulary")
ok(identical(ss_kv("a=1;b=x;c=1e-4"), list(a = 1, b = "x", c = 1e-4)) && identical(ss_kv(""), list()) && throws(ss_kv("a")), "ss_kv() parses key=value;...")
ok(ss_seed(20261216, 1, 1, 1) != ss_seed(20261216, 1, 2, 1) && ss_seed(20261216, 1, 1, 1) != ss_seed(20261216, 2, 1, 1) && ss_seed(20261216, 1, 1, 1) != ss_seed(20261216, 1, 1, 2) &&
   identical(ss_seed(20261216, 5, 7, 2), ss_seed(20261216, 5, 7, 2)) && is.integer(ss_seed(2147483646, 99999, 999, 9)) && !is.na(ss_seed(2147483646, 99999, 999, 9)), "ss_seed() is deterministic, distinct per cell / block / stream, never NA")
s <- outer(1:300, 1:20, function(c, b) ss_seed(20261216, c, b, 1)); ok(!anyDuplicated(as.vector(s)), "ss_seed(): no collision over 300 cells x 20 blocks")
ok(is.na(ss_find_tool("no_such_program_xyz")) && !is.na(ss_find_tool("sh")), "ss_find_tool() finds sh, not a made-up program")
Sys.setenv(SS_TOOL_MY_TOOL = file.path(tmp, "absent")); ok(is.na(ss_find_tool("my-tool")), "ss_find_tool(): SS_TOOL_<NAME> naming a missing file gives NA"); Sys.unsetenv("SS_TOOL_MY_TOOL")
ok(identical(ss_missing_requirements("R:data.table,bin:sh"), character(0)) && identical(unname(ss_missing_requirements("R:noSuchPkgXyz,bin:sh")), "R:noSuchPkgXyz") && throws(ss_missing_requirements("pip:x")), "ss_missing_requirements()")
ok(identical(ss_task_key("c00012", 3, "engine_B"), "c00012.b003.engine_B") && identical(basename(ss_data_dir("/r", "c00001", 12)), "b012"), "task keys and paths")
f <- file.path(tmp, "a", "x.tsv"); ss_fwrite(data.table(a = 1:2, b = c("u", NA)), f); d <- ss_fread(f)
ok(file.exists(f) && nrow(d) == 2 && is.na(d$b[2]) && !length(list.files(dirname(f), all.files = TRUE, pattern = "^\\.tmp")), "ss_fwrite() is atomic and round-trips NA")
ok(throws(ss_fread(file.path(tmp, "nope.tsv"))), "ss_fread() stops on a missing file")
kvf <- file.path(tmp, "kv.tsv"); ss_write_kv(list(a = 1, b = "x,y", c = 0.05), kvf); ok(identical(ss_read_kv(kvf), list(a = "1", b = "x,y", c = "0.05")), "key/value files round-trip")
# --- done markers ---
run <- file.path(tmp, "run"); out <- file.path(run, "results", "o.tsv"); ss_fwrite(data.table(a = 1), out)
ok(!ss_is_done(run, "analyse", "k1"), "no marker: not done")
ss_mark_done(run, "analyse", "k1", out, list(seed = 5)); ok(ss_is_done(run, "analyse", "k1"), "marker + file: done")
ss_fwrite(data.table(a = 1:50), out); ok(!ss_is_done(run, "analyse", "k1"), "file size changed after the marker: not done")
ss_mark_done(run, "analyse", "k1", out); unlink(out); ok(!ss_is_done(run, "analyse", "k1"), "output deleted: not done")
# --- arguments ---
if (requireNamespace("optparse", quietly = TRUE)) {
    ol <- list(optparse::make_option("--run_dir", type = "character"), optparse::make_option("--workers", type = "integer", default = 1L))
    o <- ss_parse_args(ol, "d", required = "run_dir", args = c("--run_dir", "x")); ok(o$run_dir == "x" && o$workers == 1L, "ss_parse_args(): values and defaults")
    ok(throws(ss_parse_args(ol, "d", required = "run_dir", args = character(0))), "ss_parse_args(): a missing required option stops")
    ok(throws(ss_parse_args(ol, "d", args = c("--run_dir", "x", "stray"))), "ss_parse_args(): a stray positional argument stops")
    ok(throws(ss_parse_args(ol, "d", args = c("--bogus", "1"))), "ss_parse_args(): an unknown option stops")
} else cat("skip   ss_parse_args (optparse not installed)\n")

# --- dataset: write, read, validate ---
dsdir <- file.path(tmp, "data", "c00001", "b001"); ss_make_fixture(dsdir, seed = 11)
ok(identical(ss_validate_dataset(dsdir), character(0)), "the fixture dataset is valid")
ds <- ss_open_dataset(dsdir)
ok(ds$n == 60 && ds$m == 40 && ds$K == 3 && length(ds$idx$null) == 15 && length(ds$idx$causal) == 5 && length(ds$idx$bg) == 20 && ds$reps == 2, "ss_open_dataset(): sizes and variant sets")
h <- ss_read_hap(ds, 1:ds$m); ht <- ss_read_hap(ds, 1:ds$m, "true")
ok(all(dim(h$al1) == c(60, 40)) && all(h$al1 %in% 0:1) && all(h$an2 %in% 1:3), "ss_read_hap(): shapes and ranges")
ok(identical(h$al1, ht$al1) && identical(h$al2, ht$al2) && mean(h$an1 != ht$an1) > 0 && mean(h$an1 != ht$an1) < 0.2, "obs alleles = true alleles; obs backgrounds carry the call error")
sub <- ss_read_hap(ds, c(7, 3, 30)); ok(identical(sub$al2, h$al2[, c(7, 3, 30)]) && identical(sub$an1, h$an1[, c(7, 3, 30)]), "a non-contiguous, unordered variant selection reads the right columns")
one <- ss_read_hap(ds, 40L); ok(identical(one$an2, h$an2[, 40, drop = FALSE]), "the last variant alone")
hc <- ss_hapcount(h, 3); ad <- ss_anc_dose(h, 3)
ok(all(Reduce(`+`, hc) == 2) && identical(Reduce(`+`, ad), ss_dose(h)) && all(mapply(function(a, b) all(a <= b), ad, hc)), "hapcounts sum to 2; background doses sum to the total dose and never exceed the hapcount")
ok(abs(mean(ss_dose(h)[, 1]) / 2 - ds$variants$af_obs[1]) < 1e-4, "af_obs is the observed ALT frequency")
tc <- ss_tractor_chunk(ds, ds$idx$null)
ok(identical(names(tc$dosage), ds$anc) && all(dim(tc$dosage[[1]]) == c(15, 60)) && identical(tc$variant_info$ID, ds$variants$variant_id[ds$idx$null]), "ss_tractor_chunk(): variants x samples, named by background")
if (file.exists(file.path(SS_REPO, "bin", "tractor_model.R"))) {
    e <- new.env(); sys.source(file.path(SS_REPO, "bin", "tractor_model.R"), envir = e)
    ok(is.null(e$hapcount_sum_problem(tc, ds$anc)), "the existing engine's own input check (hapcount_sum_problem) accepts the chunk")
}
hd <- ss_read_hapdose(ds, 1:5); ok(identical(hd$d1, h$al1[, 1:5] + 0), "no dosage noise: haplotype dosage = hard call")
for (t in names(SS_TRAITS)) { p <- ss_pheno(ds, t, 2); ok(p$type == SS_TRAITS[[t]] && length(if (t == "tte") p$time else p$y) == 60, paste0("ss_pheno(", t, ")")) }
ok(throws(ss_pheno(ds, "quant", 3)) && throws(ss_pheno(ds, "os", 1)), "ss_pheno() refuses a replicate or trait that is not there")
p <- ss_pheno(ds, "mrd", 1); ok(mean(p$y == 0) > 0.5 && all(p$y >= 0), "the fixture's mrd is zero-heavy and non-negative")
X <- ss_covariates(ds); ok(identical(colnames(X), c("x1", "x2", "sex", "qhat_2", "qhat_3")) && !anyNA(X), "ss_covariates(): covariates + qhat_2..K")
Kn <- ss_read_kinship(ds); Gm <- ss_read_grm(ds)
ok(isSymmetric(as.matrix(Kn)) && all(diag(as.matrix(Kn)) == 0.5) && Kn[1, 2] == 0.25 && Gm[1, 2] == 0.5 && Gm[1, 3] == 0 && identical(rownames(Gm), ds$samples$iid), "kinship / GRM: sparse, symmetric, GRM = 2 x kinship")
ok(all(eigen(as.matrix(Gm), only.values = TRUE)$values > 0), "the fixture GRM is positive definite")
# dosage noise variant
dn <- file.path(tmp, "data", "c00002", "b001"); ss_make_fixture(dn, seed = 12, dosage_noise = 0.1, K = 5, cell_id = "c00002")
ok(identical(ss_validate_dataset(dn), character(0)), "a K = 5 fixture with dosage noise is valid")
d5 <- ss_open_dataset(dn); hd <- ss_read_hapdose(d5, 1:d5$m)
ok(all(hd$d1 >= 0 & hd$d1 <= 1) && any(hd$d1 > 0 & hd$d1 < 1) && max(abs(ss_dose(ss_read_hap(d5, 1:d5$m), hd) - (hd$d1 + hd$d2))) == 0, "hapdose_obs.bin: dosages in [0, 1], some fractional")
ok(length(ss_anc_dose(ss_read_hap(d5, 1:3), 5, ss_read_hapdose(d5, 1:3))) == 5, "K = 5: five background doses")
# broken datasets must be caught
brk <- function(edit, seed = 21) { d <- file.path(tmp, paste0("brk", sample.int(1e9, 1))); ss_make_fixture(d, seed = seed); edit(d); ss_validate_dataset(d) }
ok(any(grepl("_DONE", brk(function(d) unlink(file.path(d, "_DONE"))))), "caught: no _DONE marker")
ok(throws(ss_open_dataset({ d <- file.path(tmp, "nodone"); ss_make_fixture(d); unlink(file.path(d, "_DONE")); d })), "ss_open_dataset() refuses an unfinished dataset")
ok(any(grepl("expected n \\* 2 \\* m", brk(function(d) { f <- file.path(d, "hap_obs.bin"); x <- readBin(f, "raw", 1e6); writeBin(x[-1], f) }))), "caught: a haplotype file of the wrong size")
ok(any(grepl("above K", brk(function(d) { f <- file.path(d, "hap_obs.bin"); x <- readBin(f, "raw", 1e6); x[5] <- as.raw(13); writeBin(x, f) }))), "caught: a byte coding a background above K")
ok(any(grepl("missing file", brk(function(d) unlink(file.path(d, "truth.tsv"))))), "caught: a missing file")
ok(any(grepl("sum to 1", brk(function(d) { s <- ss_fread(file.path(d, "samples.tsv")); s[1, q_1 := q_1 + 0.3]; ss_fwrite(s, file.path(d, "samples.tsv")) }))), "caught: global ancestry not summing to 1")
ok(any(grepl("same order", brk(function(d) { p <- fread(file.path(d, "pheno.tsv.gz")); ss_fwrite(p[.N:1], file.path(d, "pheno.tsv.gz")) }))), "caught: phenotype rows in another order")
ok(any(grepl("lacks", brk(function(d) { p <- fread(file.path(d, "pheno.tsv.gz")); p[, mrd__r002 := NULL]; ss_fwrite(p, file.path(d, "pheno.tsv.gz")) }))), "caught: a phenotype replicate column missing")
ok(any(grepl("not of set 'causal'", brk(function(d) { v <- ss_fread(file.path(d, "variants.tsv")); v[set == "causal", set := "null"]; ss_fwrite(v, file.path(d, "variants.tsv")) }))), "caught: truth for a variant that is not causal")
ok(any(grepl("one row per background", brk(function(d) { t <- ss_fread(file.path(d, "truth.tsv")); ss_fwrite(t[-1], file.path(d, "truth.tsv")) }))), "caught: truth without every background")
ok(any(grepl("diagonal", brk(function(d) { k <- ss_fread(file.path(d, "kinship.tsv")); ss_fwrite(k[!(i == 3 & j == 3)], file.path(d, "kinship.tsv")) }))), "caught: kinship without a sample's diagonal")
ok(any(grepl("sorted", brk(function(d) { v <- ss_fread(file.path(d, "variants.tsv")); v[1, chr := 22L]; ss_fwrite(v, file.path(d, "variants.tsv")) }))), "caught: variants not sorted by chr, pos")
ok(any(grepl("K = ", brk(function(d) { m <- ss_read_kv(file.path(d, "dataset.meta.tsv")); m$K <- "8"; ss_write_kv(m, file.path(d, "dataset.meta.tsv")) }))), "caught: K outside 2..7")
ok(throws({ hh <- ss_hap_open(file.path(tmp, "bad.bin")); on.exit(try(close(hh$con), silent = TRUE), add = TRUE); ss_hap_append(hh, matrix(2L, 2, 2), matrix(0L, 2, 2), matrix(1L, 2, 2), matrix(1L, 2, 2)) }), "ss_hap_append() refuses an allele that is not 0/1")

# --- result table ---
r0 <- ss_result(variant_id = c("v000001", "v000002"), test = "total", p = c(0.5, NA), beta = c(0.1, NA))
ok(identical(r0$status, c("ok", "failed:no_p")) && all(r0$stratum == "ALL") && all(SS_METHOD_COLS %in% names(r0)), "ss_result(): fills optional columns, status and stratum")
ok(throws(ss_result(variant_id = "v1", test = "total", p = 0.5, pvalue2 = 1)), "ss_result(): an unknown column stops")
keys <- list(cell_id = "c00001", block = 1L, rep = 1L, method_id = "eng.la.base", trait = "quant", mode = "B", analysis = "la", runtime_sec = 0.5)
vid <- ds$variants$variant_id
fin <- ss_finalize(ss_result(variant_id = vid[1:3], test = c("anc1", "joint", "acat"), p = c(0.2, 0.01, 0.03), rule_spa = c(1L, NA, NA), rule_other = c("bg_dropped=0", NA, NA)), keys)
ok(identical(names(fin), names(SS_RESULT_COLS)) && is.integer(fin$block) && is.integer(fin$rule_spa) && is.character(fin$rule_other), "ss_finalize(): contract column order and types")
ok(identical(ss_validate_results(fin, ds, ss_registry()), character(0)), "a finished table validates against the dataset and the registry")
bad <- function(edit) { x <- copy(fin); edit(x); ss_validate_results(x, ds, ss_registry()) }
ok(any(grepl("unknown test", bad(function(x) x[1, test := "wald"]))), "caught: unknown test name")
ok(any(grepl("bad status", bad(function(x) x[1, `:=`(status = "error", p = NA_real_)]))), "caught: status outside the vocabulary")
ok(any(grepl("lack a p", bad(function(x) x[1, p := NA_real_]))), "caught: status ok without a p")
ok(any(grepl("carry a p", bad(function(x) x[1, status := "failed:x"]))), "caught: a failed row that carries a p")
ok(any(grepl("not in the registry", bad(function(x) x[, method_id := "my.method"]))), "caught: unregistered method id")
ok(identical(bad(function(x) x[, method_id := "meta.re2@eng.strat.base"][, `:=`(mode = "A", analysis = "meta", test = c("re2", "re2", "re2"))]), character(0)), "method_id with @upstream is accepted")
ok(any(grepl("not in the dataset", bad(function(x) x[1, variant_id := "v999999"]))), "caught: unknown variant id")
ok(any(grepl("above the dataset's K", bad(function(x) x[1, test := "anc5"]))), "caught: anc5 in a K = 3 dataset")
ok(any(grepl("stratum", bad(function(x) x[1, stratum := "EUR"]))), "caught: a stratum that is not a group of the dataset")
ok(any(grepl("duplicated row key", bad(function(x) x[2, `:=`(variant_id = x$variant_id[1], test = x$test[1])]))), "caught: duplicated row key")
ok(any(grepl("mode B", bad(function(x) x[, analysis := "mega"]))), "caught: mode B with a mode A analysis")
ok(any(grepl("rule_spa", bad(function(x) x[1, rule_spa := 2L]))), "caught: rule column outside 0/1/NA")
ok(any(grepl("key=value", bad(function(x) x[1, rule_other := "fired"]))), "caught: rule_other that is not key=value")
ok(any(grepl("columns must be exactly", ss_validate_results(fin[, -"p_base"]))), "caught: a missing column")
rf <- file.path(tmp, "res", "engine_B.results.tsv.gz"); ss_write_results(fin, rf, ds, ss_registry()); back <- ss_read_results(rf)
ok(isTRUE(all.equal(as.data.frame(back), as.data.frame(fin))), "ss_write_results() / ss_read_results() round-trip (gzip)")
ok(throws(ss_write_results(copy(fin)[1, test := "wald"], file.path(tmp, "res", "bad.tsv.gz"))) && !file.exists(file.path(tmp, "res", "bad.tsv.gz")), "ss_write_results() refuses a table that breaks the contract and writes nothing")
ok(identical(names(ss_empty_results()), names(SS_RESULT_COLS)) && identical(ss_validate_results(ss_empty_results()), character(0)), "an empty result table is valid")

# --- registry and runner ---
reg <- ss_registry()
ok(nrow(reg) == 60 && !anyDuplicated(reg$method_id), "registry.tsv: 60 methods, unique ids")
ok(all(paste0("eng.", rep(c("strat", "mega", "la"), each = 3), ".", c("base", "melded", "double")) %in% reg$method_id) && all(paste0("eng.la.", setdiff(SS_FEATURE_SETS, SS_FEATURES_MODE_A)) %in% reg$method_id) && all(paste0("eng.", rep(c("strat", "mega"), each = length(SS_FEATURES_MODE_A)), ".", SS_FEATURES_MODE_A) %in% reg$method_id) && !any(paste0("eng.la.", SS_FEATURES_MODE_A) %in% reg$method_id), "engine: base, every single feature (the mode-A-only ones in strat and mega), melded and the double-count control are registered")
ok(all(c("meta.fe", "meta.re2", "meta.mrmega", "meta.megare2", "mega.hetjoint") %in% reg$method_id), "meta layer registered (fixed effect, RE2, MR-MEGA, RE2 on mega, mega + heterogeneity joint)")
cmp <- c("regenie", "saige", "gate", "spacox", "gwasurvivr", "plink2", "genesis", "gmmat", "fastgwa", "bolt", "tractor", "tractormix", "felix")
ok(all(vapply(cmp, function(x) any(grepl(paste0("^cmp\\.", x, "\\."), reg$method_id)), NA)), "all 13 comparators registered")
ok(!grepl("tte", reg[method_id == "cmp.felix.la", traits]) && reg[method_id == "cmp.felix.la", family] == "comparator", "FELIX is a comparator without time to event")
ok(all(reg[grepl("gatevar", method_id), traits] == "tte") && all(reg[grepl("groupvar|robust", method_id), traits] == "quant,mrd"), "GATE variance is time to event only; group variance and the sandwich variance are quantitative only")
am <- ss_applicability_matrix(reg, K = 3L)
ok(nrow(am) == nrow(reg) && all(unlist(am[, names(SS_TRAITS), with = FALSE]) %in% c("ok", "not_applicable", "not_installed")) && am[method_id == "cmp.felix.la", tte] == "not_applicable", "applicability matrix: every method x trait has a recorded value")
# a toy registry around the toy method
treg <- rbind(reg[0], data.table(method_id = c("toy.ok", "toy.qonly", "toy.missing", "toy.absent", "toy.k2", "toy.meta"), family = "comparator", method_group = "cmp_r", mode = "A",
    analysis = c(rep("mega", 5), "meta"), traits = c("quant,mrd,binary,tte", "quant", "quant", "quant", "quant", "quant"), k_min = 2L, k_max = c(7L, 7L, 7L, 7L, 2L, 7L), relatives = "none",
    requires = c("", "", "R:noSuchPkgXyz", "", "", ""), needs = c("", "", "", "", "", "strat"), file = c("tests/fixture.R", "tests/fixture.R", "tests/fixture.R", "tests/none.R", "tests/fixture.R", "tests/fixture.R"),
    fn = c("ss_toy_method", "ss_toy_method", "ss_toy_method", "ss_nope", "ss_toy_method", "ss_toy_method"), args = c("toy=1", "", "", "", "", ""), note = ""))
o <- ss_run_method("toy.ok", ds, "quant", 1, registry = treg)
ok(o$call$status == "ok" && o$call$n_rows == 20 && identical(ss_validate_results(o$results, ds), character(0)) && all(o$results$runtime_sec >= 0), "runner: a method call returns valid rows and one call row")
ok(identical(names(o$call), SS_CALL_COLS), "runner: call row has the contract's columns")
o2 <- ss_run_method("toy.ok", ds, "quant", 1, registry = treg); ok(isTRUE(all.equal(o$results$p, o2$results$p)), "runner: the same call twice gives the same numbers")
if (requireNamespace("survival", quietly = TRUE)) { ot <- ss_run_method("toy.ok", ds, "tte", 2, registry = treg); ok(ot$call$status == "ok" && all(ot$results$trait == "tte"), "runner: time to event through the same signature") }
st <- function(o) c(o$call$status, o$results$variant_id, o$results$test, nrow(o$results))
ok(identical(st(ss_run_method("toy.qonly", ds, "tte", 1, registry = treg)), c("not_applicable", "*", "*", "1")), "runner: a trait outside the registry row -> one not_applicable row")
ok(identical(st(ss_run_method("toy.k2", ds, "quant", 1, registry = treg)), c("not_applicable", "*", "*", "1")), "runner: K outside k_min..k_max -> not_applicable")
ok(identical(st(ss_run_method("toy.missing", ds, "quant", 1, registry = treg)), c("not_installed", "*", "*", "1")), "runner: missing software -> one not_installed row, never silence")
ok(identical(st(ss_run_method("toy.absent", ds, "quant", 1, registry = treg)), c("failed:not_implemented", "*", "*", "1")), "runner: a registered method without code -> failed:not_implemented")
ok(identical(st(ss_run_method("toy.ok", ds, "quant", 1, args = list(fail = TRUE), registry = treg))[1], "failed:planted failure"), "runner: an error inside a method -> failed:<reason>, the run goes on")
ok(identical(st(ss_run_method("toy.ok", ds, "quant", 1, args = list(missing_tool = TRUE), registry = treg))[1], "not_installed"), "runner: a method may itself return ss_status()")
ss_bad_method <- function(ds, trait, mode, args) data.table(variant_id = ds$variants$variant_id[1], test = "wald", p = 0.5)
treg2 <- copy(treg)[method_id == "toy.ok", `:=`(fn = "ss_bad_method")]
ok(grepl("^failed:contract: unknown test", ss_run_method("toy.ok", ds, "quant", 1, registry = treg2)$call$status), "runner: a return value that breaks the contract -> failed:contract")
ok(throws(ss_run_method("toy.meta", ds, "quant", 1, registry = treg)), "runner: a meta method without upstream rows is a caller error (stops)")
om <- ss_run_method("toy.meta", ds, "quant", 1, upstream = o$results, registry = treg); ok(om$call$method_id == "toy.meta@toy.ok", "runner: a meta method is recorded as <method>@<upstream>")
ok(throws(ss_run_method("nope", ds, "quant", 1, registry = treg)), "runner: an unregistered method id stops")
og <- ss_run_method("toy.ok", ds, "quant", 1, args = list(spa_cutoff = 1.5), registry = treg, tag = "c1.5")
ok(all(og$results$method_id == "toy.ok#c1.5") && identical(ss_validate_results(og$results, ds, treg), character(0)) && ss_base_method("meta.re2#x@eng.strat.melded#c1.5") == "meta.re2", "runner: a settings sweep is recorded as <method>#<tag> and still validates")
ok(throws(ss_run_method("toy.ok", ds, "quant", 1, registry = treg, tag = "a b")), "runner: a sweep tag with a space stops")
sw <- ss_sweeps(); ok(nrow(sw) >= 10 && all(sw$rule %in% c(SS_RULES, "rule_bg_floor")) && "c2" %in% sw$tag, "sweeps.tsv reads; the default saddlepoint cutoff 2 is one of its steps")
ib <- ss_read_ibd(ds); ok(nrow(ib) == 10 && all(ib$ibd1 == 1) && all(ib$kinship == 0.25) && ib$iid1[1] == "s0001", "ss_read_ibd(): the related pairs with their IBD probabilities")
ok(any(grepl("ibd1 / 4", brk(function(d) { k <- ss_fread(file.path(d, "kinship.tsv")); k[i != j, kinship := 0.125]; ss_fwrite(k, file.path(d, "kinship.tsv")) }))), "caught: kinship that disagrees with its IBD probabilities")
all_ <- ss_run_methods(c("toy.ok", "toy.qonly", "toy.missing"), ds, traits = c("quant", "binary"), reps = 1:2, registry = treg)
ok(nrow(all_$calls) == 12 && identical(ss_validate_results(all_$results, ds), character(0)) && sum(all_$calls$status == "ok") == 6 && sum(all_$calls$status == "not_installed") == 2 && sum(all_$calls$status == "not_applicable") == 4,
   "ss_run_methods(): 3 methods x 2 traits x 2 replicates = 12 calls, none lost")
real <- suppressMessages(ss_run_methods(c("eng.la.melded", "cmp.felix.la"), ds, traits = c("quant", "tte"), reps = 1))
ok(nrow(real$calls) == 4 && all(grepl("^(ok|not_installed|not_applicable|failed:)", real$calls$status)) && real$calls[method_id == "cmp.felix.la" & trait == "tte", status] == "not_applicable" &&
   identical(ss_validate_results(real$results, ds, reg), character(0)),
   paste0("real registry through the runner: every call recorded (", paste(unique(real$calls$status), collapse = " / "), "), FELIX not applicable to time to event, results valid"))

# --- grid ---
f <- ss_grid_factors()
ok(nrow(f) == 38 && all(c("n", "k_anc", "fam_share", "fst", "af_gap_local", "effect_pattern", "maf", "prevalence", "event_rate", "nonph", "competing_rate", "mrd_zero_share", "dosage_noise", "la_error", "minority_share", "frailty_misfit", "visit_detection", "seed") %in% f$factor), "grid_factors.tsv: 38 factors")
centre <- as.data.table(c(list(cell_id = "c00001", design = "centre", stepped = "none"), setNames(as.list(f$centre), f$factor)))
g2 <- rbind(centre, copy(centre)[, `:=`(cell_id = "c00002", design = "oat", stepped = "fam_share", fam_share = "0.5")])
gf <- file.path(tmp, "grid.tsv"); ss_fwrite(g2, gf); g <- ss_read_grid(gf)
ok(nrow(g) == 2 && is.integer(g$n) && is.numeric(g$fst) && g$fam_share[2] == 0.5 && identical(names(g), ss_grid_cols()), "a centre + one-step grid reads with typed columns")
ok(all(vapply(f$factor[nzchar(f$steps)], function(x) f$centre[f$factor == x] %in% ss_factor_steps(f, x), NA)), "every stepped factor's centre is one of its steps")
gb <- function(edit) { x <- copy(g); edit(x); ss_validate_grid(x) }
ok(any(grepl("k_anc", gb(function(x) x[1, k_anc := 8L]))), "caught: k_anc = 8")
ok(any(grepl("c00001, c00002", gb(function(x) x[2, cell_id := "c00007"]))), "caught: cell ids out of sequence")
ok(any(grepl("not in grid_factors", gb(function(x) x[2, stepped := "colour"]))), "caught: stepping an unknown factor")
ok(any(grepl("effect_pattern", gb(function(x) x[1, effect_pattern := "sideways"]))), "caught: unknown effect pattern")
ok(any(grepl("minority_share", gb(function(x) x[1, minority_share := 0.5]))), "caught: minority share above 1 / K")
ok(any(grepl("admix_mean", gb(function(x) x[1, admix_mean := "0.5,0.6"]))), "caught: admix_mean of the wrong length")
ok(any(grepl("frailty_misfit must be one of", gb(function(x) x[1, frailty_misfit := "lognormal"]))) && any(grepl("needs h2_bg > 0", gb(function(x) x[1, `:=`(frailty_misfit = "gamma", h2_bg = 0)]))) &&
   !length(gb(function(x) x[1, frailty_misfit := "positive_stable"])), "frailty_misfit: an unknown law and a misfit without a polygenic part are caught; positive_stable at the centre is valid")
ok(any(grepl("visit_detection must be one of", gb(function(x) x[1, visit_detection := "monthly"]))) && !length(gb(function(x) x[1, visit_detection := "6mo"])), "visit_detection: an unknown schedule is caught; 6mo is valid")
ok(isTRUE(all.equal(ss_admix_mean("auto", 4, 0.1), c(0.3, 0.3, 0.3, 0.1))) && isTRUE(all.equal(ss_admix_mean("0.2,0.8", 2, 0.1), c(0.2, 0.8))), "ss_admix_mean(): auto and explicit")


# --- summaries ---
ci <- ss_binom_ci(c(0, 5, 100), c(100, 100, 100)); bt <- binom.test(5, 100)$conf.int
ok(ci$lo[1] == 0 && ci$hi[3] == 1 && abs(ci$lo[2] - bt[1]) < 1e-12 && abs(ci$hi[2] - bt[2]) < 1e-12, "ss_binom_ci() is the exact (Clopper-Pearson) interval")
set.seed(3); pu <- runif(2e5); ok(abs(ss_lambda(pu, 0.5) - 1) < 0.03 && abs(ss_lambda(pu, 0.01) - 1) < 0.03 && is.na(ss_lambda(NA_real_)) && ss_lambda(pu^2, 0.5) > 1.5, "ss_lambda(): about 1 under the null at the median and in the tail, above 1 when inflated")
sd_ <- file.path(tmp, "summary"); dir.create(sd_)
ok(length(ss_validate_summary_dir(sd_)) == length(SS_SUMMARY_SPECS), "an empty summary folder: every table reported missing")
for (nm in names(SS_SUMMARY_SPECS)) ss_fwrite(as.data.table(setNames(replicate(length(SS_SUMMARY_SPECS[[nm]]), numeric(0), simplify = FALSE), SS_SUMMARY_SPECS[[nm]])), file.path(sd_, paste0(nm, ".tsv")))
ok(identical(ss_validate_summary_dir(sd_), character(0)), "summary tables with the contract's columns validate")
ss_fwrite(data.table(a = 1), file.path(sd_, "power.tsv")); ok(any(grepl("power.tsv: columns", ss_validate_summary_dir(sd_))), "caught: a summary table with other columns")

# --- the Cauchy combination (ss_cauchy; engine eng_acat and comparators cmp_cauchy are this function) ---
rel <- function(a, b) abs(a / b - 1)
cc <- ss_cauchy(rbind(c(1, 1e-10, NA, NA), c(1, 5e-8, NA, NA), c(1, 1, 1, 1e-8), c(1, 1, 1, 1), c(1, NA, NA, NA)))
ok(rel(cc[1], 2e-10) < 1e-3, sprintf("ss_cauchy(c(1, 1e-10)) = %.3g: a p of 1 does not swamp the hit (about 2 x 1e-10, the 2-term Cauchy dilution)", cc[1]))
ok(rel(cc[2], 1e-7) < 1e-3, sprintf("ss_cauchy(c(1, 5e-8)) = %.3g (about 1e-7)", cc[2]))
ok(rel(cc[3], 4e-8) < 1e-3, sprintf("ss_cauchy(three 1s and 1e-8) = %.3g (about 4 x 1e-8)", cc[3]))
ok(abs(cc[4] - 0.99) < 1e-12 && abs(cc[5] - 0.99) < 1e-12, "ss_cauchy: an all-1 row (and a single p of 1) gives 0.99 = 1 - SS_CAUCHY_EPS, never above 1")
ok(identical(ss_cauchy(rbind(c(0.995, 1e-10))), ss_cauchy(rbind(c(1, 1e-10)))) && ss_cauchy(rbind(c(0.98, 1e-10))) < ss_cauchy(rbind(c(0.99, 1e-10))),
   "ss_cauchy: every p above 0.99 enters as 0.99 (truncation), below it as itself")
ok(abs(ss_cauchy(rbind(c(0.03, 0.03))) - 0.03) < 1e-12 && abs(ss_cauchy(rbind(c(0.01, NA))) - 0.01) < 1e-12 && is.na(ss_cauchy(rbind(c(NA_real_, NA_real_)))) &&
   ss_cauchy(rbind(c(0, 1))) == 0 && ss_cauchy(rbind(c(1e-300, 0.5))) > 0 && ss_cauchy(rbind(c(1e-300, 0.5))) < 1e-299,
   "ss_cauchy: equal p stay, NA left out (a row of NA gives NA), any p = 0 gives 0, tiny p do not underflow")
ok(abs(ss_cauchy(rbind(c(1e-16, 0.5))) - 2e-16) / 2e-16 < 1e-3 && abs(ss_cauchy(rbind(c(2e-15, 0.5))) - 4e-15) / 4e-15 < 1e-3, "ss_cauchy: the tail form below 1e-15 and tan() above it agree at the switch")
set.seed(11); Uc <- matrix(runif(3e5 * 3), ncol = 3); pc <- ss_cauchy(Uc)
lim3 <- function(a, n) stats::qbinom(c(5e-4, 1 - 5e-4), n, a) / n
ok(all(vapply(c(0.01, 0.001), function(a) { r <- mean(pc < a); l <- lim3(a, nrow(Uc)); r >= l[1] && r <= l[2] }, NA)),
   sprintf("ss_cauchy is calibrated after the truncation: 300,000 rows of 3 independent uniforms give %.5f at 0.01 and %.5f at 0.001 (99.9 %% binomial limits)", mean(pc < 0.01), mean(pc < 0.001)))

cat(sprintf("\n%d passed, %d failed\n", npass, nfail))
quit(status = if (nfail) 1L else 0L)
