# simstudy/comparators/tractormix.R: Tractor-Mix (cmp.tractormix.la)
# ============================================================================
# Mode B, everyone in one model; score tests of the per-background ALT doses on a GMMAT null model that has the
# dataset's pedigree GRM as kinship matrix (relatives are in the model). quant / mrd (gaussian) and binary (binomial).
#   null:  GMMAT::glmmkin(fixed = y ~ covariates, data, id = "IID", kins = GRM, family = gaussian() | binomial())
#          (Tractor-Mix README, "Step 1: fit the null model": "Model_Null = glmmkin(fixed = Pheno ~ ..., data = ...,
#           id = 'ID', kins = GRM, family = binomial(link = 'logit'))")
#   test:  source("TractorMix.score.R"); TractorMix.score(obj, infiles = c(<anc0.dosage.txt>, ...), AC_threshold = 50,
#          outfiles, n_core, chunk_size)                       (TractorMix.score.R, the function's signature and roxygen)
#   Output: CHR POS ID REF ALT Chi2 P, then per background Eff_anc<k> SE_anc<k> Pval_anc<k>, AC_count<k> and
#   include_anc<k>. P = the joint test (df = the number of backgrounds kept at that variant); a background whose ALT
#   count is not above AC_threshold is dropped from the variant's model.
# The dosage files are Tractor's (cmp_tractor_files); Tractor-Mix's anc<k> (from 0) is the contract's anc<k+1>.
# n_core: TractorMix.score refuses n_core >= the machine's cores and uses n_core - 1 workers above 1; the wrapper
# passes max(1, threads).
# Status: NOT executed here (GMMAT is not installed). The parser is unit-tested on a canned table. UNVERIFIED: the
# spelling of the AC / include columns in the output of the installed version (they only feed mac and rule_other).
# ============================================================================
if (!exists("SS_CMP_COMMON")) sys.source(file.path(SS_ROOT, "comparators", "common.R"), envir = globalenv())
if (!exists("cmp_gmmat_null")) sys.source(file.path(SS_ROOT, "comparators", "gmmat.R"), envir = globalenv())
if (!exists("cmp_cauchy")) sys.source(file.path(SS_ROOT, "comparators", "tractor.R"), envir = globalenv())

cmp_register_probe("tractormix", function() {
    p <- ss_find_tool("TractorMix.score.R"); if (is.na(p)) return(cmp_probe_result("tractormix", detail = "TractorMix.score.R not found (set SS_TOOL_TRACTORMIX_SCORE_R to its path)"))
    need <- c("GMMAT", "data.table", "Matrix", "abind", "doParallel", "foreach", "dplyr"); miss <- need[!vapply(need, ss_has_pkg, NA)]
    if (length(miss)) return(cmp_probe_result("tractormix", p, detail = paste0("TractorMix.score.R needs R package(s) ", paste(miss, collapse = ", ")), installed = FALSE))
    cmp_probe_result("tractormix", p, NA_character_, detail = paste0("GMMAT=", utils::packageVersion("GMMAT")))
})

# cmp_parse_tractormix(file, K): the wide table -> long rows: joint (df = backgrounds kept) and anc1..ancK
cmp_parse_tractormix <- function(file, K) {
    d <- data.table::fread(file, sep = "\t", header = TRUE, na.strings = c("NA", "NaN", ""))
    need <- c("ID", "Chi2", "P", unlist(lapply(0:(K - 1L), function(k) paste0(c("Eff_anc", "SE_anc", "Pval_anc"), k))))
    miss <- setdiff(need, names(d)); if (length(miss)) ss_stop(basename(file), " lacks column(s) ", paste(head(miss, 6), collapse = ", "), " (not a Tractor-Mix result for K = ", K, "?)")
    col <- function(stems, k) { nm <- intersect(paste0(stems, k), names(d))[1]; if (is.na(nm)) rep(NA_real_, nrow(d)) else as.numeric(d[[nm]]) }
    inc <- vapply(0:(K - 1L), function(k) { v <- col(c("include_anc", "include_anc_"), k); ifelse(is.na(v), !is.na(d[[paste0("Pval_anc", k)]]), v != 0) }, logical(nrow(d)))
    inc <- matrix(inc, nrow(d)); kept <- rowSums(inc)
    per <- data.table::rbindlist(lapply(0:(K - 1L), function(k) {
        b <- as.numeric(d[[paste0("Eff_anc", k)]]); s <- as.numeric(d[[paste0("SE_anc", k)]])
        r <- data.table::data.table(variant_id = as.character(d$ID), test = paste0("anc", k + 1L), beta = b, se = s, stat = b / s, df = 1, p = as.numeric(d[[paste0("Pval_anc", k)]]),
                                    mac = col(c("AC_count", "AC_anc", "AC_count_anc"), k), status = NA_character_)
        r[!inc[, k + 1L] & is.na(p), status := "not_applicable"]; r
    }))
    joint <- data.table::data.table(variant_id = as.character(d$ID), test = "joint", stat = as.numeric(d$Chi2), df = kept, p = as.numeric(d$P), status = NA_character_)
    joint[kept == 0 & is.na(p), status := "not_applicable"]
    out <- data.table::rbindlist(list(joint, per), fill = TRUE)
    out[, rule_other := paste0("anc_kept=", rep(kept, K + 1L))]
    out
}
ss_cmp_tractormix <- function(ds, trait, mode, args) {
    no <- cmp_require("tractormix"); if (!is.null(no)) return(no)
    type <- SS_TRAITS[[trait]]; if (type == "tte") return(ss_status("not_applicable", "Tractor-Mix has no time-to-event model"))
    ph <- ss_pheno(ds, trait, args$rep); keep <- which(!is.na(ph$y))
    prefix <- cmp_tractor_files(ds, args); infiles <- sprintf("%s.anc%d.dosage.txt", prefix, 0:(ds$K - 1L))
    obj <- cmp_gmmat_null(ds, ph, keep, pooling = "la")
    env <- new.env(parent = globalenv()); sys.source(ss_cmp_probe("tractormix")$path, envir = env)
    out <- file.path(args$tmpdir, "tractormix.txt"); ac <- as.integer(cmp_num(args$ac_threshold, 50))
    env$TractorMix.score(obj = obj, infiles = infiles, AC_threshold = ac, outfiles = out, n_core = max(1L, as.integer(args$threads %||% 1L)), chunk_size = 2048)
    r <- cmp_parse_tractormix(cmp_need_file(out, "TractorMix.score"), ds$K)
    r[, `:=`(p_base = p, n = length(keep), rule_other = paste0(rule_other, ";", cmp_kv(ac_threshold = ac, grm = "pedigree", input = "hardcall")))]
    cmp_finish(r)
}
