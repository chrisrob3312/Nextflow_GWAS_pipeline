# simstudy/lib/constants.R: the fixed vocabulary of the study (INTERFACES.md sections 1, 3). Change it only with INTERFACES.md.
`%||%` <- function(a, b) if (is.null(a)) b else a

SS_FORMAT_VERSION <- "1"

# --- traits ---------------------------------------------------------------------------------------------------------
# trait id -> trait type. MRD is a QUANTITATIVE trait (zero-heavy), never a type of its own.
SS_TRAITS <- c(quant = "quantitative", mrd = "quantitative", binary = "binary", tte = "tte")
SS_TRAIT_TYPES <- c("quantitative", "binary", "tte")

# --- modes ------------------------------------------------------------------------------------------------------------
SS_MODES <- c("A", "B")                                   # A: ancestry-stratified / mega; B: local-ancestry aware
SS_ANALYSES <- c("stratum", "meta", "mega", "la")         # A: stratum, meta, mega; B: la
SS_K_RANGE <- 2:7                                         # local-ancestry backgrounds; never assume 3

# --- status -----------------------------------------------------------------------------------------------------------
SS_STATUS_OK <- "ok"; SS_STATUS_NA <- "not_applicable"; SS_STATUS_NOT_INSTALLED <- "not_installed"
SS_STATUS_REGEX <- "^(ok|not_applicable|not_installed|failed:[^\t\n]+)$"
ss_failed <- function(reason) paste0("failed:", substr(gsub("[\t\n\r]+", " ", trimws(as.character(reason)[1])), 1, 200))

# --- test names -------------------------------------------------------------------------------------------------------
#   total        1-df total-dose test (the standard GWAS test)
#   shared       1-df shared effect across backgrounds in the local-ancestry model (local ancestry adjusted)
#   anc<k>       1-df effect on background k (k = 1..K, the dataset's background order)
#   joint        K-df joint test of the per-background effects
#   het          (K-1)-df heterogeneity across backgrounds (mode B) or Cochran's Q across strata (meta layer)
#   acat         Cauchy combination of joint and the per-background tests
#   primary      the method's own headline p when it is none of the above (e.g. a comparator's combined test)
#   fe           fixed-effect inverse-variance meta-analysis across strata
#   re2          Han-Eskin RE2
#   mrmega, mrmega_het_anc, mrmega_het_res   MR-MEGA's association, ancestry-correlated and residual heterogeneity
#   mega_main, mega_het, mega_joint          pooled model: main effect, genotype-by-group heterogeneity, their joint test
#   mega_re2     the combination of the mega test with RE2 (RE2 on top of mega)
#   *            the single row of a method call that produced no variant rows (status says why)
SS_TEST_REGEX <- "^(total|shared|anc[1-7]|joint|het|acat|primary|fe|re2|mrmega|mrmega_het_anc|mrmega_het_res|mega_main|mega_het|mega_joint|mega_re2|\\*)$"

# --- the result table (order is part of the contract) -----------------------------------------------------------------
SS_RESULT_COLS <- c(
    cell_id = "character", block = "integer", rep = "integer", method_id = "character", trait = "character",
    mode = "character", analysis = "character", stratum = "character", variant_id = "character", test = "character",
    df = "numeric", beta = "numeric", se = "numeric", stat = "numeric", p = "numeric", p_base = "numeric",
    n = "integer", mac = "numeric", mac_events = "numeric",
    rule_spa = "integer", rule_firth = "integer", rule_refit = "integer", rule_other = "character",
    runtime_sec = "numeric", status = "character")
# what a method function returns (the runner fills the rest)
SS_METHOD_COLS <- c("stratum", "variant_id", "test", "df", "beta", "se", "stat", "p", "p_base", "n", "mac", "mac_events",
                    "rule_spa", "rule_firth", "rule_refit", "rule_other", "status")
SS_METHOD_REQUIRED <- c("variant_id", "test", "p")

# one row per method call (zero-row calls included): <group>.calls.tsv
SS_CALL_COLS <- c("cell_id", "block", "rep", "method_id", "trait", "mode", "analysis", "status", "n_rows", "n_ok",
                  "runtime_sec", "seed", "started", "node")

# --- engine features (INTERFACES.md section 3.3) ----------------------------------------------------------------------
SS_FEATURES <- c("spa", "spamix", "spamixlocal", "spagrm", "gatevar", "groupvar", "firth", "acat")
SS_FEATURES_MODE_A <- "robust"                                                 # features of mode A only (no eng.la.<feature> id)
SS_FEATURE_SETS <- c("base", SS_FEATURES, SS_FEATURES_MODE_A, "melded", "double")

# --- summaries ----------------------------------------------------------------------------------------------------------
SS_ALPHAS <- c(0.05, 0.01, 1e-3, 1e-4, 1e-5, 1e-6, 5e-8)
SS_LAMBDA_Q <- c(0.5, 0.1, 0.01, 0.001)
SS_SET <- c("bg", "null", "causal")

# --- summary tables (INTERFACES.md section 4): <run>/summary/<name>.tsv, columns in this order ------------------------
SS_SUMMARY_KEYS <- c("cell_id", "method_id", "trait", "mode", "analysis", "stratum", "test")
SS_SUMMARY_SPECS <- list(
    type1   = c(SS_SUMMARY_KEYS, "alpha", "n_tests", "n_reject", "rate", "ci_lo", "ci_hi", "ratio", "resolvable"),
    lambda  = c(SS_SUMMARY_KEYS, "quantile", "n_tests", "lambda"),
    power   = c(SS_SUMMARY_KEYS, "alpha", "n_tests", "n_reject", "power", "ci_lo", "ci_hi"),
    effect  = c(SS_SUMMARY_KEYS, "n_est", "truth_mean", "bias", "rel_bias", "emp_sd", "mean_se", "se_ratio", "coverage95", "rmse"),
    rules   = c(SS_SUMMARY_KEYS, "rule", "band", "alpha", "n_tests", "n_reject", "rate", "ci_lo", "ci_hi"),
    runtime = c("cell_id", "method_id", "trait", "mode", "analysis", "n_calls", "n_ok", "n_not_applicable", "n_not_installed", "n_failed",
                "sec_total", "sec_median", "sec_per_1k_tests"),
    status  = c("cell_id", "method_id", "trait", "mode", "analysis", "status", "n_calls"),
    cells   = c("cell_id", "blocks_planned", "blocks_simulated", "blocks_analysed", "replicates_analysed"))
SS_RULES <- c("rule_spa", "rule_firth", "rule_refit")
SS_RULE_BANDS <- c("not_fired", "fired", "just_below", "just_above")
