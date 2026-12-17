# simstudy/comparators/tractor.R: Tractor as published (cmp.tractor.la)
# ============================================================================
# Mode B, everyone in one model, NO relatedness term (a planted-fault comparator in cells with families). Linear
# regression for quant / mrd, logistic for binary; no time to event.
#   Rscript run_tractor.R --hapdose <prefix> --phenofile <file> --covarcollist <a,b,...|none> --method linear|logistic
#                         --output <file> --sampleidcol IID --phenocol y --chunksize <n> --nthreads <n>
#   (Atkinson-Lab/Tractor, scripts/run_tractor.R, the make_option() block; README "Step 3: Running Tractor".
#    <prefix>.anc<k>.dosage.txt and <prefix>.anc<k>.hapcount.txt, k = 0..K-1, are the inputs; the model is
#    y ~ hapcount_anc0..anc(K-2) + dosage_anc0..anc(K-1) + covariates.)
#   Output: CHR POS ID REF ALT N, then per background AF_anc<k> LAprop_anc<k> beta_anc<k> se_anc<k> pval_anc<k>
#   tval_anc<k>, and LApval_anc<k> LAeff_anc<k> for the K-1 local-ancestry terms. Dosage = ALT copies: beta is for ALT.
#   Tractor's anc<k> (from 0) is the contract's anc<k+1>.
# Tractor reports per-background tests only. The wrapper adds `acat`, the Cauchy combination of the K per-background
# p-values (rule_other says so): Tractor has no joint test of its own.
# The registry asks for `bin:run_tractor.py`; Tractor >= 1.4 ships scripts/run_tractor.R instead. The wrapper takes the
# path from SS_TOOL_RUN_TRACTOR_PY (or PATH) and runs it with Rscript when its name ends in .R, with python3 otherwise
# (the old run_tractor.py: --hapdose --phe --method --out, covariates = every other column of the phenotype file;
# unverified_flags for that route: it was not available to check).
# Status: EXECUTED here with scripts/run_tractor.R of the master branch (see tests/cmp/test_real_tools.R).
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())

# the Rscript that runs run_tractor.R: this session's, or SS_TOOL_TRACTOR_RSCRIPT (an R that has Tractor's packages,
# e.g. doParallel and dplyr, when the analysis env does not)
cmp_tractor_rscript <- function() { r <- Sys.getenv("SS_TOOL_TRACTOR_RSCRIPT", ""); if (nzchar(r)) r else file.path(R.home("bin"), "Rscript") }
# another R must not inherit this session's R_HOME and library paths: it is started through env -u
cmp_tractor_cmd <- function() { rs <- cmp_tractor_rscript()
    if (rs == file.path(R.home("bin"), "Rscript")) list(prog = rs, pre = character(0))
    else list(prog = Sys.which("env")[[1]], pre = c("-u", "R_HOME", "-u", "R_LIBS", "-u", "R_LIBS_SITE", "-u", "R_LIBS_USER", "-u", "R_SHARE_DIR", "-u", "R_INCLUDE_DIR", "-u", "R_DOC_DIR", rs)) }
cmp_register_probe("tractor", function() {
    p <- ss_find_tool("run_tractor.py"); if (is.na(p)) p <- ss_find_tool("run_tractor.R")
    if (is.na(p)) return(cmp_probe_result("tractor", detail = "run_tractor.R / run_tractor.py not found (set SS_TOOL_RUN_TRACTOR_PY to the script's path)"))
    isR <- grepl("\\.R$", p, ignore.case = TRUE)
    if (isR) { need <- c("optparse", "data.table", "R.utils", "dplyr", "doParallel"); rs <- cmp_tractor_rscript()
        miss <- if (rs == file.path(R.home("bin"), "Rscript")) need[!vapply(need, ss_has_pkg, NA)] else {
            cm <- cmp_tractor_cmd(); o <- suppressWarnings(system2(cm$prog, c(cm$pre, "-e", shQuote(sprintf("cat(setdiff(c(%s), rownames(installed.packages())))", paste0("'", need, "'", collapse = ",")))), stdout = TRUE, stderr = FALSE))
            if (!is.null(attr(o, "status"))) return(cmp_probe_result("tractor", p, detail = paste0("SS_TOOL_TRACTOR_RSCRIPT does not run: ", rs), installed = FALSE))
            strsplit(paste(o, collapse = " "), " +")[[1]] }
        miss <- miss[nzchar(miss)]
        if (length(miss)) return(cmp_probe_result("tractor", p, detail = paste0("run_tractor.R needs R package(s) ", paste(miss, collapse = ", "), " (in ", rs, ")"), installed = FALSE)) }
    cmp_probe_result("tractor", p, NA_character_, detail = paste0("script=", if (isR) paste0("R; Rscript=", cmp_tractor_rscript()) else "python"))
})

# cmp_cauchy(P): Cauchy combination (ACAT, Liu & Xie 2020) across the columns of a matrix of p-values, equal weights;
# NA columns are left out per row; the small-p form 1 / (p pi) below 1e-15.
cmp_cauchy <- function(P) {
    P <- as.matrix(P); P[!is.na(P) & P > 1 - 1e-15] <- 1 - 1e-15                           # S10: a p of 1 must not force the combination to 1
    t <- ifelse(P < 1e-15, 1 / (P * pi), tan((0.5 - P) * pi)); k <- rowSums(!is.na(P))
    s <- rowSums(t, na.rm = TRUE) / k
    out <- ifelse(s > 1e15, 1 / (s * pi), stats::pcauchy(s, lower.tail = FALSE)); out[k == 0] <- NA_real_; out
}
# cmp_parse_tractor(file, K): Tractor's wide table -> long rows, tests anc1..ancK
cmp_parse_tractor <- function(file, K) {
    d <- data.table::fread(file, sep = "\t", header = TRUE, na.strings = c("NA", "NaN", ""))
    need <- c("ID", unlist(lapply(0:(K - 1L), function(k) paste0(c("beta_anc", "se_anc", "pval_anc"), k))))
    miss <- setdiff(need, names(d)); if (length(miss)) ss_stop(basename(file), " lacks column(s) ", paste(head(miss, 6), collapse = ", "), " (not a Tractor result for K = ", K, "?)")
    n <- if ("N" %in% names(d)) as.integer(d$N) else NA_integer_
    data.table::rbindlist(lapply(0:(K - 1L), function(k) {
        b <- as.numeric(d[[paste0("beta_anc", k)]]); s <- as.numeric(d[[paste0("se_anc", k)]])
        af <- d[[paste0("AF_anc", k)]]; lp <- d[[paste0("LAprop_anc", k)]]
        data.table::data.table(variant_id = as.character(d$ID), test = paste0("anc", k + 1L), beta = b, se = s, stat = b / s, df = 1, p = as.numeric(d[[paste0("pval_anc", k)]]), n = n,
            mac = if (!is.null(af) && !is.null(lp)) { h <- 2 * n * lp; pmin(af * h, (1 - af) * h) } else NA_real_)
    }))
}
ss_cmp_tractor <- function(ds, trait, mode, args) {
    no <- cmp_require("tractor"); if (!is.null(no)) return(no)
    type <- SS_TRAITS[[trait]]; if (type == "tte") return(ss_status("not_applicable", "Tractor has no time-to-event model"))
    ph <- ss_pheno(ds, trait, args$rep); keep <- seq_len(ds$n)
    if (anyNA(ph$y)) ss_stop("Tractor needs a phenotype for every person of the dosage files; ", sum(is.na(ph$y)), " are missing")
    script <- ss_cmp_probe("tractor")$path; isR <- grepl("\\.R$", script, ignore.case = TRUE)
    prefix <- cmp_tractor_files(ds, args)
    d <- cmp_pheno_table(ds, ph, keep); cov <- attr(d, "covars"); d[, FID := NULL]
    pre <- file.path(args$tmpdir, "tractor"); f <- cmp_write_table(d, paste0(pre, ".pheno.tsv")); out <- paste0(pre, ".sumstats.txt")
    method <- if (type == "binary") "logistic" else "linear"
    cm <- cmp_tractor_cmd()
    if (isR) cmp_exec(cm$prog, c(cm$pre, script, "--hapdose", prefix, "--phenofile", f, "--covarcollist", if (length(cov)) paste(cov, collapse = ",") else "none", "--method", method,
                      "--output", out, "--sampleidcol", "IID", "--phenocol", "y", "--chunksize", "2000", "--nthreads", as.character(as.integer(args$threads %||% 1L))), paste0(pre, ".stdout"), "run_tractor.R")
    else cmp_exec(Sys.which("python3")[[1]], c(script, "--hapdose", prefix, "--phe", f, "--method", method, "--out", out), paste0(pre, ".stdout"), "run_tractor.py")
    r <- cmp_parse_tractor(cmp_need_file(out, "Tractor"), ds$K)
    r[, `:=`(p_base = p, rule_other = cmp_kv(model = method, relatives = "ignored", input = "hardcall"))]
    w <- data.table::dcast(r, variant_id ~ test, value.var = "p")
    ac <- data.table::data.table(variant_id = w$variant_id, test = "acat", p = cmp_cauchy(as.matrix(w[, -1])), n = r$n[match(w$variant_id, r$variant_id)],
                                 rule_other = cmp_kv(combo = "cauchy_of_anc_tests", by = "wrapper"))
    cmp_finish(data.table::rbindlist(list(r, ac), fill = TRUE))
}
