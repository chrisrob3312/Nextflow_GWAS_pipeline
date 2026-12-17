# simstudy/engine/engine.R: the integrated engine (INTERFACES.md section 3.3)
# ---------------------------------------------------------------------------------------------------------------------
#   run_gwas(dataset, trait, rep, mode = "stratified" | "mega" | "local", features = "melded", <rule cutoffs>, ...)
#       the user-facing function: every setting is an argument; 'settings' may name a key / value file whose entries
#       fill in arguments that were not given.
#   ss_engine(ds, trait, mode, args)     the registry function of the 31 ids eng.<strat|mega|la>.<features>
#   eng_plan(features, type, pooling)    what a feature set means, as options of the components
# ONE score-test core, five components; a feature is an OPTION of a component, never a second pass over a p-value:
#   (a) null model with the relatedness term           null_model.R   eng_null()
#   (b) variance of the score                          null_model.R   eng_projector(): plain | model (GRM-projected;
#                                                      GATE-style for Cox; per-group residual variance through the null)
#   (c) genotype null distribution + THE saddlepoint   cgf.R          eng_af(), eng_cgf_chunk(), eng_spa_two_sided()
#   (d) automatic rules, cutoffs as arguments, rule_* columns          R1 saddlepoint (spa_cutoff, spa_skew_eps),
#                                                      R2 Firth (firth_events), R3 refit (refit_p), R5 background floor
#                                                      (bg_min_count); mac_min is the variant gate
#   (e) mode B tests for K backgrounds                 total, shared, anc<k>, joint, het, acat, primary
#   (f) Firth / exact refit at hits                    bin/tractor_model.R exact_refit()
# Reused from bin/tractor_model.R (sourced, not copied): se_from_p, mac_minor, ginv_sym, exact_refit (coxph / glm / Firth
# fitters), spa_prepare + cgf_emp + cgf_binom + spa_two_sided (the trait-side saddlepoints of feature 'spa'). The Cauchy
# combination is lib/util.R ss_cauchy() (bin/ acat()'s formula, plus a truncation of p at 0.99 that bin/ acat() does not
# have). Nothing in bin/ was changed.
# ---------------------------------------------------------------------------------------------------------------------
if (!exists("SS_ROOT")) stop("source simstudy/lib/ss_lib.R first (it defines SS_ROOT and SS_REPO)")
local({
    e <- globalenv()
    if (!exists("exact_refit", envir = e)) sys.source(file.path(SS_REPO, "bin", "tractor_model.R"), envir = e)
    for (f in c("linalg.R", "null_model.R", "cgf.R")) sys.source(file.path(SS_ROOT, "engine", f), envir = e)
})

ENG_FEATURES <- c("base", "spa", "spamix", "spamixlocal", "spagrm", "gatevar", "groupvar", "robust", "firth", "acat", "melded", "double", "lagakos")
# 'lagakos' is a TEST option (off by default; no registry id): see eng_plan()
ENG_TESTS_1DF <- c("total", "shared")

# eng_plan(): the options each feature set picks. A single feature is "base + that one part".
#   variance  plain | model      spa  none | trait | geno      af  pooled | individual | local | both | stacked
#   dep       indep | pairs      ratio  TRUE = the variance ratio applied ON TOP of the pair CGF (double correction)
eng_plan <- function(features, type, pooling) {
    if (!features %in% ENG_FEATURES) stop("unknown feature set '", features, "' (", paste(ENG_FEATURES, collapse = ", "), ")")
    la <- pooling == "la"
    why <- NULL
    if (features %in% c("spamixlocal", "acat") && !la) why <- paste0("feature '", features, "' exists in the local-ancestry mode only")
    if (features == "gatevar" && type != "tte") why <- "the GATE-style variance is for time to event"
    if (features == "groupvar" && type != "quantitative") why <- "per-group residual variance is for quantitative traits"
    if (features == "robust" && type != "quantitative") why <- "the sandwich (robust) variance is for quantitative traits"
    if (features == "robust" && la) why <- "the sandwich (robust) variance exists in mega and stratified mode only"
    if (features == "lagakos" && type != "tte") why <- "the Lagakos-type test is for time to event"
    if (features == "firth" && type == "quantitative") why <- "the Firth refit is for binary and time-to-event traits"
    p <- list(features = features, not_applicable = why,
              variance = if (type == "tte") "plain" else "model",                # base: what a standard tool does (today: plain Cox information)
              groupvar = FALSE, groupvar_rule = FALSE, gvar_always = FALSE, robust = FALSE, spa = "none", af = "pooled", dep = "indep", ratio = FALSE, firth = FALSE, acat = FALSE, joint = "model")
    melded <- features %in% c("melded", "double")
    if (features == "spa") p$spa <- "trait"
    if (features == "spamix") { p$spa <- "geno"; p$af <- "individual" }
    if (features == "spamixlocal") { p$spa <- "geno"; p$af <- "local" }
    if (features == "spagrm") { p$spa <- "geno"; p$dep <- "pairs" }
    # TEST option 'lagakos' (off by default, not in the registry): the score on the Cox null's martingale residuals with
    # its variance taken from the genotype side, conditional on the allele count (a permutation-type variance that does
    # not lean on the Cox information; the idea of Lagakos & Schoenfeld's robustness results for the PH score test) and
    # the relatives' pair term when pairs are present; R1 then sends large |z| to the genotype-side saddlepoint. The
    # exact definition the study wants is to be checked against the source before it is used for a result.
    if (features == "lagakos") { p$spa <- "geno"; p$dep <- "pairs"; p$gvar_always <- TRUE }
    if (features == "gatevar" || melded) p$variance <- "model"
    if (features == "groupvar" || (melded && type == "quantitative")) p$groupvar <- TRUE
    if (melded && type == "quantitative") p$groupvar_rule <- TRUE                 # rule R6: melded fits it only where the spreads differ
    if (features == "robust") p$robust <- TRUE                                   # sandwich variance of the score (mode A, quantitative)
    if (features == "firth" || (melded && type != "quantitative")) p$firth <- TRUE
    if (features == "acat" || (melded && la)) p$acat <- TRUE
    if (melded) { p$spa <- "geno"; p$af <- if (la) "both" else "individual"; p$dep <- "pairs" }
    if (features == "double") { p$ratio <- TRUE; if (la) p$af <- "stacked" }
    # S3: in mega / stratified mode the melded p of a time-to-event trait never uses the GATE-style variance: without
    # related pairs tau = 0 and it IS the plain Cox information; with pairs the normal p and the saddlepoint come from
    # the genotype side (gvar=1). Its tau-Psi projection would feed only p_base, beta and se, at the cost of the
    # Woodbury solves, so it is skipped there (var=plain in rule_other). In local-ancestry mode it stays: it enters the
    # p through the local-ancestry-adjusted residual of each background test. The single feature 'gatevar' keeps it.
    if (melded && type == "tte" && !la) p$variance <- "plain"
    if (p$spa == "geno" && la) p$joint <- "sum"                                   # the saddlepoint reaches the joint test through its parts
    p
}

# Cauchy combination over the columns of a matrix of p-values, row by row: ss_cauchy() in lib/util.R, the one
# implementation the engine, the comparators (cmp_cauchy) and the meta layer share. Every p is truncated at
# 1 - SS_CAUCHY_EPS (0.01) first, so a p of 1 cannot swamp a small one (c(1, 1e-10) gives 2e-10, not 1); see ss_cauchy().
eng_acat <- function(P) ss_cauchy(P)

# rule R6: Brown-Forsythe test of equal residual spread across the ancestry groups (median-centred, so the zero-heavy
# MRD-like trait does not trip it by skewness alone), on the marginal residuals y - X beta of the common-variance null.
# Groups of under 10 people are left out (eng_null pools them too). NA when fewer than two groups are left.
.eng_bf_p <- function(nul, group) {
    e <- as.numeric(nul$y - nul$X1 %*% nul$beta); g <- as.character(group)
    big <- names(which(table(g) >= 10L)); k <- g %in% big
    if (length(big) < 2L) return(NA_real_)
    e <- e[k]; g <- factor(g[k]); z <- abs(e - stats::ave(e, g, FUN = stats::median))
    stats::anova(stats::lm(z ~ g))[["Pr(>F)"]][1]
}
.eng_num_arg <- function(x, default) { if (is.null(x) || (length(x) == 1 && (is.na(x) || identical(x, "NA") || identical(x, "")))) return(default); v <- suppressWarnings(as.numeric(x)); if (is.na(v)) stop("not a number: ", x); v }
.eng_flag_arg <- function(x, default) { if (is.null(x)) return(default); if (is.logical(x)) return(isTRUE(x)); toupper(as.character(x)) %in% c("TRUE", "T", "1", "YES") }

# --- the null-model cache ---------------------------------------------------------------------------------------------
# A null model depends on the dataset, the trait, the replicate, the people analysed (the stratum, or everyone) and the
# null-relevant options (per-group residual variance, backend), never on the variants or on any rule cutoff. So it is
# fitted once per (dataset, trait, replicate, people, null options) and reused across feature sets, sweeps and variant
# blocks within one R process (a chain task runs every method id of its group in one process). The score-variance
# operator (eng_projector) and the related pairs are kept alongside. Keys are hashes of those inputs (the pheno file's
# size and time stamp included, so a rewritten dataset is never served stale); the memory cache holds one dataset at a
# time (a new dataset folder empties it) and at most 'ss.engine.cache_max' null models (option, default 400; a null is
# a few MB at n = 10,000). The large Cox variance operators are kept for the 4 most recent nulls only.
# Optional disk layer: null_cache_dir (run_gwas argument) or the environment variable SS_ENGINE_CACHE_DIR names a
# folder shared by the processes of a run (e.g. engine_A's mega and engine_B's local-ancestry calls fit the same
# everyone-null); each null is one <hash>.rds, written atomically. args$tmpdir is not used for it: the runner deletes
# that folder after every call. Every row says where its null came from: null_cache=fit|memory|disk in rule_other.
# eng_cache_clear() empties the memory cache; eng_cache_stats() counts fits and hits.
.ENG_CACHE <- new.env(parent = emptyenv())
eng_cache_clear <- function() { rm(list = ls(.ENG_CACHE, all.names = TRUE), envir = .ENG_CACHE); invisible(NULL) }
eng_cache_stats <- function() list(fit = .ENG_CACHE$n_fit %||% 0L, memory = .ENG_CACHE$n_memory %||% 0L, disk = .ENG_CACHE$n_disk %||% 0L,
                                   nulls = length(.ENG_CACHE$nul), projectors = length(.ENG_CACHE$proj))
.eng_hash <- function(x) {
    if (requireNamespace("digest", quietly = TRUE)) return(digest::digest(x, algo = "xxhash64"))
    f <- tempfile("engkey"); on.exit(unlink(f)); saveRDS(x, f, compress = FALSE); unname(tools::md5sum(f))
}
.eng_cache_count <- function(what) assign(paste0("n_", what), (get0(paste0("n_", what), envir = .ENG_CACHE) %||% 0L) + 1L, envir = .ENG_CACHE)
# fit() is called only on a miss; an error from it is cached too (the same inputs fail the same way)
.eng_null_cached <- function(key, fit, dir = NULL) {
    E <- .ENG_CACHE
    if (!identical(E$dataset, key$dataset)) { eng_cache_clear(); E$dataset <- key$dataset; E$nul <- list(); E$proj <- list() }
    h <- .eng_hash(key)
    if (!is.null(E$nul[[h]])) { .eng_cache_count("memory"); return(list(nul = E$nul[[h]], hash = h, how = "memory")) }
    f <- if (!is.null(dir) && nzchar(dir) && dir.exists(dir)) file.path(dir, paste0("engnull_", h, ".rds")) else NULL
    nul <- NULL; how <- "fit"
    if (!is.null(f) && file.exists(f)) { nul <- tryCatch(readRDS(f), error = function(e) NULL); if (!is.null(nul)) how <- "disk" }
    if (is.null(nul)) {
        nul <- tryCatch(fit(), error = function(e) e)
        if (!is.null(f) && !inherits(nul, "error")) { tmp <- paste0(f, ".", Sys.getpid(), ".tmp")
            ok <- tryCatch({ saveRDS(nul, tmp); file.rename(tmp, f) }, error = function(e) FALSE); if (!isTRUE(ok) && file.exists(tmp)) unlink(tmp) }
    }
    .eng_cache_count(how)
    cap <- getOption("ss.engine.cache_max", 400L)
    if (length(E$nul) >= cap) E$nul <- E$nul[-seq_len(length(E$nul) - cap + 1L)]
    E$nul[[h]] <- nul
    list(nul = nul, hash = h, how = how)
}
.eng_proj_cached <- function(h, nul, variance) {
    E <- .ENG_CACHE; k <- paste(h, variance)
    if (!is.null(E$proj[[k]])) return(E$proj[[k]])
    P <- eng_projector(nul, variance)
    if (length(E$proj) >= 4L) E$proj <- E$proj[-1L]
    E$proj[[k]] <- P
    P
}
.eng_dataset_key <- function(ds) {
    f <- file.path(ds$dir, "pheno.tsv.gz"); fi <- file.info(f)
    paste(normalizePath(ds$dir, mustWork = FALSE), ds$cell_id, ds$block, fi$size, format(fi$mtime, "%Y%m%d%H%M%OS3"), sep = "|")
}

run_gwas <- function(dataset, trait, rep = 1L, mode = c("stratified", "mega", "local"), features = "melded",
                     spa_cutoff = 2, spa_skew_eps = NA, firth_events = 10, refit_p = 1e-4, bg_min_count = 10, mac_min = 10, groupvar_p = 0.01,
                     dosage = FALSE, variants = NULL, null_backend = "auto", refit_replaces = NULL,
                     af_min_mac = 20, af_slope_p = 0.05, p_se = TRUE, min_n = 30, min_events = 10, block_size = NULL,
                     null_cache_dir = Sys.getenv("SS_ENGINE_CACHE_DIR", ""), settings = NULL, verbose = FALSE) {
    if (!is.null(settings)) {                                                    # a settings file fills in what was not given
        kv <- ss_read_kv(settings); given <- names(as.list(match.call()))[-1]
        for (k in setdiff(intersect(names(kv), names(formals(run_gwas))), c(given, "dataset", "settings"))) assign(k, kv[[k]])
    }
    mode <- match.arg(mode)
    # which p a refit at a hit writes (S2): the single feature 'firth' exists to show what the refit does, so on its own
    # the refit p IS the p ("all"); everywhere else the refit fills beta / se and the p stays the scan p ("effect").
    # melded / double keep ONE p rule whatever is asked: the scan p (the saddlepoint where R1 fired); the refit p is in
    # rule_other (p_refit=)
    refit_replaces <- if (features %in% c("melded", "double")) "effect" else if (is.null(refit_replaces) || identical(refit_replaces, "") || identical(refit_replaces, "NA"))
                          (if (features == "firth") "all" else "effect") else match.arg(refit_replaces, c("effect", "all"))
    ds <- if (inherits(dataset, "ss_dataset")) dataset else ss_open_dataset(dataset)
    if (!trait %in% names(SS_TRAITS)) ss_stop("unknown trait '", trait, "'")
    type <- SS_TRAITS[[trait]]; pooling <- c(stratified = "strat", mega = "mega", local = "la")[[mode]]
    a <- list(spa_cutoff = .eng_num_arg(spa_cutoff, 2), spa_skew_eps = .eng_num_arg(spa_skew_eps, NA_real_), firth_events = .eng_num_arg(firth_events, 10),
              refit_p = .eng_num_arg(refit_p, 1e-4), bg_min_count = .eng_num_arg(bg_min_count, 10), mac_min = .eng_num_arg(mac_min, 10), groupvar_p = .eng_num_arg(groupvar_p, 0.01),
              dosage = .eng_flag_arg(dosage, FALSE), null_backend = null_backend, refit_replaces = refit_replaces,
              af_min_mac = .eng_num_arg(af_min_mac, 20), af_slope_p = .eng_num_arg(af_slope_p, 0.05), p_se = .eng_flag_arg(p_se, TRUE),
              min_n = .eng_num_arg(min_n, 30), min_events = .eng_num_arg(min_events, 10), block_size = block_size, verbose = verbose,
              null_cache_dir = null_cache_dir, trait = trait, rep = as.integer(rep), dskey = .eng_dataset_key(ds))
    if (a$spa_cutoff < 0 || a$refit_p < 0 || a$refit_p > 1 || a$bg_min_count < 0 || a$mac_min < 0) ss_stop("run_gwas: a cutoff is out of range")
    plan <- eng_plan(features, type, pooling)
    if (!is.null(plan$not_applicable)) return(ss_status("not_applicable", plan$not_applicable))
    idx <- if (is.null(variants)) c(ds$idx$null, ds$idx$causal) else if (is.character(variants)) match(variants, ds$variants$variant_id) else as.integer(variants)
    if (!length(idx) || anyNA(idx) || any(idx < 1L | idx > ds$m)) ss_stop("run_gwas: 'variants' must be variant ids or row numbers of the dataset")
    idx <- sort(unique(idx))
    ph <- ss_pheno(ds, trait, rep); Xall <- ss_covariates(ds); grm <- ss_read_grm(ds); ibd <- ss_read_ibd(ds)
    subsets <- if (pooling == "strat") lapply(setNames(ds$groups, ds$groups), function(g) which(ds$samples$group == g)) else list(ALL = seq_len(ds$n))
    out <- vector("list", length(subsets)); info <- list()
    for (s in seq_along(subsets)) {
        r <- .eng_run_subset(ds, subsets[[s]], names(subsets)[s], idx, ph, Xall, grm, ibd, plan, a, type, pooling)
        out[[s]] <- r$rows; info[[names(subsets)[s]]] <- r$info
    }
    res <- data.table::rbindlist(out, use.names = TRUE, fill = TRUE)
    attr(res, "null") <- info; attr(res, "plan") <- plan
    res
}

ss_engine <- function(ds, trait, mode, args) {
    feats <- args$features %||% ss_stop("ss_engine: args$features is missing"); pooling <- args$pooling %||% ss_stop("ss_engine: args$pooling is missing")
    if (!pooling %in% c("strat", "mega", "la")) ss_stop("ss_engine: pooling must be strat, mega or la")
    if ((mode == "B") != (pooling == "la")) return(ss_status("not_applicable", paste0("pooling '", pooling, "' does not belong to mode ", mode)))
    run_gwas(ds, trait, rep = args$rep %||% 1L, mode = c(strat = "stratified", mega = "mega", la = "local")[[pooling]], features = feats,
             spa_cutoff = args$spa_cutoff %||% 2, spa_skew_eps = args$spa_skew_eps %||% NA, firth_events = args$firth_events %||% 10,
             refit_p = args$refit_p %||% 1e-4, bg_min_count = args$bg_min_count %||% 10, mac_min = args$mac_min %||% 10, groupvar_p = args$groupvar_p %||% 0.01,
             dosage = args$dosage %||% FALSE, variants = args$variants, null_backend = args$null_backend %||% "auto",
             refit_replaces = args$refit_replaces, af_min_mac = args$af_min_mac %||% 20, af_slope_p = args$af_slope_p %||% 0.05,
             p_se = args$p_se %||% TRUE, min_n = args$min_n %||% 30, min_events = args$min_events %||% 10, block_size = args$block_size,
             null_cache_dir = args$null_cache_dir %||% Sys.getenv("SS_ENGINE_CACHE_DIR", ""))
}

# rows of a subset that is not analysed (too small, or the null model failed): one row per variant x test, no p
.eng_na_rows <- function(ds, idx, stratum, tests, status, n) {
    data.table::rbindlist(lapply(tests, function(t) ss_result(variant_id = ds$variants$variant_id[idx], test = t, p = NA_real_, stratum = stratum, n = n, status = status)), use.names = TRUE, fill = TRUE)
}

.eng_run_subset <- function(ds, keep, stratum, idx, ph, Xall, grm, ibd, plan, a, type, pooling) {
    la <- pooling == "la"; K <- ds$K; n <- length(keep)
    tests <- if (la) c("total", "shared", paste0("anc", seq_len(K)), "joint", "het", if (plan$acat) c("acat", "primary")) else "total"
    ev <- if (type == "tte") ph$event[keep] else if (type == "binary") ph$y[keep] else NULL
    small <- n < a$min_n || (!is.null(ev) && (sum(ev == 1) < a$min_events || (type == "binary" && sum(ev == 0) < a$min_events)))
    if (small) return(list(rows = .eng_na_rows(ds, idx, stratum, tests, "not_applicable", n), info = list(status = "too small")))
    X <- Xall[keep, , drop = FALSE]
    fit_null <- function(gv) {
        key <- list(dataset = a$dskey, trait = a$trait, rep = a$rep, type = type, keep = keep, groupvar = gv && type == "quantitative", backend = a$null_backend,
                    entry = if (type == "tte" && !is.null(ph$entry)) .eng_hash(ph$entry[keep]), version = 1L)
        .eng_null_cached(key, function() eng_null(type, y = if (type != "tte") ph$y[keep], time = if (type == "tte") ph$time[keep], event = if (type == "tte") ph$event[keep],
                                                  entry = if (type == "tte" && !is.null(ph$entry)) ph$entry[keep],
                                                  X = X, grm = grm[keep, keep, drop = FALSE], group = ds$samples$group[keep], groupvar = gv, backend = a$null_backend),
                         dir = a$null_cache_dir)
    }
    gv_tag <- ""
    if (plan$groupvar && plan$groupvar_rule) {
        # melded: the per-group residual variance enters only when the groups' residual spreads differ (rule R6,
        # Brown-Forsythe test on the common-variance null's residuals, p below groupvar_p); otherwise melded keeps the
        # base null and reduces to it exactly
        nc0 <- fit_null(FALSE); bf <- if (inherits(nc0$nul, "error")) NA_real_ else .eng_bf_p(nc0$nul, ds$samples$group[keep])
        use <- !is.na(bf) && bf < a$groupvar_p
        gv_tag <- sprintf(";groupvar=%d;bf_p=%s", as.integer(use), format(signif(bf, 3)))
        plan$groupvar <- use
    }
    nc <- fit_null(plan$groupvar)
    nul <- nc$nul
    if (inherits(nul, "error")) return(list(rows = .eng_na_rows(ds, idx, stratum, tests, ss_failed(paste0("null_model: ", conditionMessage(nul))), n), info = list(status = conditionMessage(nul))))
    Xc <- nul$X1[, colnames(nul$X1) != "(Intercept)", drop = FALSE]
    st <- list(ds = ds, keep = keep, stratum = stratum, n = n, K = K, la = la, type = type, plan = plan, a = a, nul = nul, ev = ev,
               proj = .eng_proj_cached(nc$hash, nul, plan$variance), Xc = Xc, tests = tests,
               Xa = if (plan$af %in% c("individual", "both", "stacked")) eng_clean_design(X[, grep("^qhat_", colnames(X)), drop = FALSE], intercept = TRUE) else NULL,
               pairs = if (plan$dep == "pairs") eng_pairs(ibd, keep, ds$samples) else NULL,
               share = if (la) as.matrix(ds$samples[keep, paste0("qhat_", seq_len(K)), with = FALSE]) else NULL)
    if (plan$robust) st$res <- as.numeric(nul$y - nul$X1 %*% nul$beta)              # marginal residual for the sandwich variance
    if (plan$spa == "trait") st$tspa <- spa_prepare(if (type == "binary") "bernoulli" else "empirical", resid = nul$r, X = if (ncol(Xc)) Xc else NULL,
                                                    mu = if (type == "binary") nul$mu else NULL, cutoff = a$spa_cutoff)
    refit_how <- ""
    if (plan$firth) {
        # The exact refit (bin/tractor_model.R exact_refit). With relatives: time to event refits with coxme (frailty on the
        # GRM, re-estimated with the variant) when coxme is installed; otherwise, and for binary traits always, the refit
        # is the fixed-effects fit WITHOUT the relatedness term and every row says so (refit=no_rel). The random effects
        # of the null cannot stand in as a covariate: they are a function of each person's own outcome.
        Xr <- if (ncol(Xc)) Xc else NULL; rel <- nul$tau > 0
        if (type == "tte" && !is.null(nul$entry) && any(nul$entry > 0)) {
            # S10: bin/tractor_model.R exact_refit() fits Surv(time, event) and cannot take entry times; a refit that
            # ignored the left truncation would replace a correct scan by a wrong refit, so the refit is skipped
            st$a$refit_p <- 0; refit_how <- ";refit=skipped_entry" }
        else if (type == "tte" && rel && ss_has_pkg("coxme")) { ids <- as.character(seq_len(n)); Kd <- as.matrix(nul$Psi); dimnames(Kd) <- list(ids, ids)
            st$refit <- list(type = "coxme", K = Kd, ids = ids, time = nul$time, event = nul$event, strata = NULL, X = Xr); refit_how <- ";refit=coxme" }
        else { st$refit <- if (type == "tte") list(type = "cox", time = nul$time, event = nul$event, strata = NULL, X = Xr) else list(type = "binary", y = nul$y, X = Xr)
            refit_how <- if (rel) ";refit=no_rel" else ";refit=plain" }
    }
    st$tag <- sprintf("null=%s;tau=%s;var=%s;af=%s;rel=%s%s", if (grepl("^fallback", nul$backend)) "fallback" else if (grepl("^coxme", nul$backend)) "coxme" else "fixed",
                      format(signif(nul$tau, 4)), plan$variance, if (plan$spa == "geno") plan$af else "na",
                      if (plan$spa == "geno") (if (is.null(st$pairs)) "indep" else paste0("pairs", st$pairs$P)) else "na", paste0(refit_how, if (!nul$converged) ";null_conv=0" else "", ";null_cache=", nc$how, gv_tag))
    pcols <- if (la) 2L * K - 1L else 1L
    B <- a$block_size %||% max(20L, min(500L, as.integer(floor(1.2e7 / (n * (pcols + 2L))))))
    blocks <- split(idx, ceiling(seq_along(idx) / B))
    rows <- data.table::rbindlist(lapply(blocks, function(ix) .eng_block(st, ix)), use.names = TRUE, fill = TRUE)
    list(rows = rows, info = list(status = "ok", backend = nul$backend, tau = nul$tau, s2 = nul$s2, s2_groups = nul$s2_groups, converged = nul$converged,
                                  iter = nul$iter, relatedness = nul$relatedness, n = n))
}

# --- one block of variants ------------------------------------------------------------------------------------------------
.eng_block <- function(st, ix) {
    ds <- st$ds; keep <- st$keep; n <- st$n; K <- st$K; la <- st$la; plan <- st$plan; a <- st$a; r <- st$nul$r; B <- length(ix)
    h <- ss_read_hap(ds, ix); h <- lapply(h, function(m) m[keep, , drop = FALSE])
    hd <- NULL
    if (a$dosage) { hd <- ss_read_hapdose(ds, ix); hd <- lapply(hd, function(m) m[keep, , drop = FALSE]) }
    x1 <- if (is.null(hd)) h$al1 + 0 else hd$d1; x2 <- if (is.null(hd)) h$al2 + 0 else hd$d2
    if (la) { AN1 <- h$an1; AN2 <- h$an2; Kb <- K } else { AN1 <- AN2 <- matrix(1L, n, B); Kb <- 1L }
    Hk <- lapply(seq_len(Kb), function(k) (AN1 == k) + (AN2 == k)); Dk <- lapply(seq_len(Kb), function(k) x1 * (AN1 == k) + x2 * (AN2 == k))
    G <- x1 + x2; alt <- colSums(G); mac <- mac_minor(alt, 2 * n)
    Tk <- vapply(Dk, colSums, numeric(B)); dim(Tk) <- c(B, Kb); Hs <- vapply(Hk, colSums, numeric(B)); dim(Hs) <- c(B, Kb)
    mac_k <- matrix(mac_minor(Tk, Hs), B, Kb)
    testable <- mac >= a$mac_min & mac > 0
    minor_alt <- alt <= n                                                        # which allele is the minor one
    cev <- function(D, H, minor) if (is.null(st$ev)) rep(NA_real_, B) else {      # minor-allele carriers with the event / among cases
        car <- D > 0; if (any(!minor)) car[, !minor] <- (D < H)[, !minor]; as.numeric(crossprod(car, st$ev == 1)) }
    ev_tot <- cev(G, 2, minor_alt)
    # ---- (b) the score and its model variance, all variants at once ----
    T1 <- list()                                                                 # the 1-df tests: U, V, beta, se, mac, ev, usable
    PG <- NULL; zs <- NULL; extra <- rep("", B); gvar <- FALSE
    if (!la) {
        PG <- st$proj(G); Ut <- as.numeric(crossprod(G, r)); Vt <- colSums(G * PG)
        T1$total <- list(U = Ut, V = Vt, beta = Ut / Vt, se = 1 / sqrt(Vt), mac = mac, ev = ev_tot, ok = testable & Vt > 0)
        if (plan$robust) {
            # sandwich (robust) variance of the score: U = sum_i (PG)_i e_i with e = y - X beta (P X = 0), so its variance
            # without the model's residual-variance assumption is sum over families (connected relatedness components)
            # of (sum_i (PG)_i e_i)^2, times n / (n - p) (HC1). The model variance Vt stays the information (beta = U / Vt).
            Vr <- colSums(rowsum(PG * st$res, st$nul$comp, reorder = FALSE)^2) * n / max(n - ncol(st$nul$X1), 1)
            T1$total$V <- Vt^2 / Vr; T1$total$se <- sqrt(Vr) / Vt; T1$total$ok <- T1$total$ok & Vr > 0
            extra <- paste0(extra, ";robust=1;v_ratio=", format(signif(Vr / Vt, 4), trim = TRUE))
        }
    } else {
        cols <- c(Hk[seq_len(K - 1L)], Dk); p <- length(cols); iz <- seq_len(K - 1L); id <- K - 1L + seq_len(K)
        PA <- lapply(cols, st$proj)
        A <- array(0, c(B, p + 1L, p + 1L))
        for (i in seq_len(p)) { A[, i, p + 1L] <- A[, p + 1L, i] <- as.numeric(crossprod(cols[[i]], r))
            for (j in i:p) A[, i, j] <- A[, j, i] <- colSums(cols[[i]] * PA[[j]]) }
        d0 <- vapply(seq_len(p), function(i) A[, i, i], numeric(B)); dim(d0) <- c(B, p)
        Ut <- rowSums(A[, id, p + 1L, drop = FALSE]); Vt <- rowSums(A[, id, id, drop = FALSE])
        T1$total <- list(U = Ut, V = Vt, beta = Ut / Vt, se = 1 / sqrt(Vt), mac = mac, ev = ev_tot, ok = testable & Vt > 0)
        zdone <- matrix(FALSE, B, K - 1L)
        for (z in iz) { sw <- eng_sweep(A, z, d0[, z], tol = 1e-7); A <- sw$A; zdone[, z] <- sw$done }
        gam <- A[, iz, p + 1L]; dim(gam) <- c(B, K - 1L); gam[!zdone] <- 0        # coefficients of the local-ancestry terms
        AZD <- A[, iz, id, drop = FALSE]                                           # M_ZZ^-1 M_ZD
        Uc <- A[, id, p + 1L]; dim(Uc) <- c(B, K); Vc <- A[, id, id, drop = FALSE]; c1 <- A[, p + 1L, p + 1L]
        sU <- rowSums(Uc); sV <- rowSums(Vc)
        T1$shared <- list(U = sU, V = sV, beta = sU / sV, se = 1 / sqrt(sV), mac = mac, ev = ev_tot, ok = testable & sV > 0)
        want <- testable & (mac_k >= a$bg_min_count) & (mac_k > 0)                 # rule R5: a background's own test, and its place in joint / acat
        kdone <- matrix(FALSE, B, K)
        for (k in seq_len(K)) { sw <- eng_sweep(A, id[k], d0[, id[k]], tol = 1e-7, do = want[, k]); A <- sw$A; kdone[, k] <- sw$done }
        bk <- A[, id, p + 1L]; dim(bk) <- c(B, K); vk <- -vapply(seq_len(K), function(k) A[, id[k], id[k]], numeric(B)); dim(vk) <- c(B, K); vk[!kdone | !(vk > 0)] <- NA_real_
        for (k in seq_len(K)) T1[[paste0("anc", k)]] <- list(U = Uc[, k], V = 1 / vk[, k], beta = bk[, k], se = sqrt(vk[, k]), mac = mac_k[, k],
                                                               ev = cev(Dk[[k]], Hk[[k]], Tk[, k] <= Hs[, k] - Tk[, k]), ok = kdone[, k] & !is.na(vk[, k]))
        nk <- rowSums(kdone); jstat <- pmax(c1 - A[, p + 1L, p + 1L], 0)
        sUk <- rowSums(Uc * kdone); sVk <- vapply(seq_len(B), function(v) 0, 0)
        sVk <- rowSums(matrix(Vc, B, K * K) * (kdone[, rep(seq_len(K), K), drop = FALSE] & kdone[, rep(seq_len(K), each = K), drop = FALSE]))
        hstat <- pmax(jstat - ifelse(sVk > 0, sUk^2 / sVk, 0), 0)
        Vinv <- -A[, id, id, drop = FALSE]                                         # (V_c restricted to the kept backgrounds)^-1
        if (plan$spa == "geno") { zs <- matrix(r, n, B); for (z in iz) zs <- zs - PA[[z]] * rep(gam[, z], each = n) }   # LA-adjusted residual, per variant
        if (plan$spa != "trait") rm(PA)
    }
    for (t in names(T1)) { T1[[t]]$z <- T1[[t]]$beta / T1[[t]]$se; T1[[t]]$p_base <- 2 * stats::pnorm(-abs(T1[[t]]$z)); T1[[t]]$p <- T1[[t]]$p_base
        T1[[t]]$fired <- rep(FALSE, B); T1[[t]]$fail <- rep(FALSE, B) }
    # ---- (c) + (d) rule R1: the saddlepoint ----
    if (plan$spa == "geno") {
        af <- eng_af(plan$af, Dk, Hk, st$Xa, a$af_min_mac, a$af_slope_p)
        if (any(af$n_grad > 0L)) extra <- paste0(extra, ";af_grad=", af$n_grad)
        Q1 <- eng_af_get(af, seq_len(B), AN1); Q2 <- eng_af_get(af, seq_len(B), AN2)
        gs <- .eng_geno_stats(st, T1, la, Kb, n, B, r, zs, Hk, AN1, AN2, Q1, Q2, af)
        cols <- list()
        # Which variance gives the normal p (S1: a part enters only when its rule fires):
        #   related pairs in the analysed set (and a feature that models them: spagrm, melded, double), or a feature
        #   whose score has no model variance (lagakos): the genotype-side variance, given the allele count, with the
        #   pairs term (rule "rel"; rule_other gvar=1);
        #   otherwise the model variance, so that the p equals base wherever R1 does not fire (gvar=0).
        # R1 (|z| above spa_cutoff, or the skewness term above spa_skew_eps) then sends the variant to the saddlepoint.
        gvar <- plan$gvar_always || (plan$dep == "pairs" && !is.null(st$pairs) && st$pairs$P > 0)
        extra <- paste0(extra, ";gvar=", as.integer(gvar))
        for (t in names(T1)) {
            g <- gs[[t]]; var <- if (plan$dep == "pairs") g$var_rel else g$var_ind
            scale <- if (plan$ratio && gvar) sqrt(pmax(g$var_rel / g$var_ind, 1e-12)) else 1   # negative control: relatives corrected twice
            zg <- if (gvar) (g$s - g$mean) / sqrt(var) / scale else T1[[t]]$z
            okv <- T1[[t]]$ok & is.finite(zg)
            fire <- abs(zg) >= a$spa_cutoff
            if (!is.na(a$spa_skew_eps)) fire <- fire | (abs(g$skew) * pmax(zg^2 - 1, 0) * stats::dnorm(zg) / (6 * stats::pnorm(-abs(zg))) > a$spa_skew_eps)
            fire <- fire & okv
            T1[[t]]$p <- ifelse(okv, if (gvar) 2 * stats::pnorm(-abs(zg)) else T1[[t]]$p_base, NA_real_); T1[[t]]$fired <- fire; T1[[t]]$ok <- okv
            if (any(fire)) cols[[t]] <- data.table::data.table(test = t, v = which(fire), s = g$s[fire], scale = if (length(scale) == 1L) 1 else scale[fire])
        }
        if (length(cols)) {
            cols <- data.table::rbindlist(cols, use.names = TRUE, fill = TRUE)
            ps <- .eng_geno_spa(st, cols, la, Kb, n, r, zs, AN1, AN2, Q1, Q2, af, Tk, alt)
            for (t in unique(cols$test)) { m <- cols$test == t; T1[[t]]$p[cols$v[m]] <- ps[m]; T1[[t]]$fail[cols$v[m]] <- is.na(ps[m]) }
        }
    } else if (plan$spa == "trait") {
        for (t in names(T1)) {
            fl <- which(T1[[t]]$ok & abs(T1[[t]]$z) > a$spa_cutoff)
            for (v in fl) {
                g <- if (!la || t == "total") G[, v] else {
                    cw <- if (t == "shared") rep(1, K) else { k <- as.integer(sub("anc", "", t)); w <- Vinv[v, k, ] * kdone[v, ]; w / sqrt(Vinv[v, k, k]) }
                    Dm <- vapply(Dk, function(D) D[, v], numeric(n)); Zm <- vapply(Hk[iz], function(H) H[, v], numeric(n)); dim(Zm) <- c(n, K - 1L)
                    AZ <- matrix(AZD[v, , ], K - 1L, K); AZ[!zdone[v, ], ] <- 0
                    as.numeric(Dm %*% cw - Zm %*% (AZ %*% cw)) }
                pv <- .eng_trait_spa(st$tspa, g, T1[[t]]$z[v])
                T1[[t]]$p[v] <- pv; T1[[t]]$fired[v] <- TRUE; T1[[t]]$fail[v] <- is.na(pv)
            }
        }
    }
    # ---- (e) the K-df tests and the combinations ----
    multi <- list()
    if (la) {
        P1 <- vapply(seq_len(K), function(k) { x <- T1[[paste0("anc", k)]]; ifelse(x$ok & !x$fail, x$p, NA_real_) }, numeric(B)); dim(P1) <- c(B, K)
        jp_model <- ifelse(nk > 0, stats::pchisq(jstat, nk, lower.tail = FALSE), NA_real_)
        if (plan$joint == "sum") {
            # The 'sum' form adds the kept backgrounds' (corrected) 1-df chi-squares, an approximation (each anc<k> is
            # conditional on the others, so they are near-independent, not exactly). It is used ONLY on a row where a
            # correction reached the per-background p: a background's saddlepoint fired (R1), or the whole subset uses
            # the genotype-side variance (gvar=1: related pairs with a pair-modelling feature, or lagakos). On every
            # other row each anc<k> p IS base's normal p, so the joint p is base's own quadratic form U' V^-1 U on nk df
            # (jp_model), bit for bit; rule_other says which form a row got (joint=model|sum). This is the 1-df rule
            # S1 (normal p below the cutoff, saddlepoint above it, as SPACox / SAIGE do) carried to the K-df test.
            anyfail <- rowSums(vapply(seq_len(K), function(k) T1[[paste0("anc", k)]]$fail, logical(B)) |> matrix(B, K)) > 0
            js <- rowSums(ifelse(is.na(P1), 0, stats::qchisq(pmax(P1, 1e-300), 1, lower.tail = FALSE)))
            jfired <- rowSums(vapply(seq_len(K), function(k) T1[[paste0("anc", k)]]$fired, logical(B)) |> matrix(B, K)) > 0
            use_sum <- jfired | isTRUE(gvar)
            anyfail <- anyfail & use_sum
            jp <- ifelse(nk > 0 & !anyfail, ifelse(use_sum, stats::pchisq(js, nk, lower.tail = FALSE), jp_model), NA_real_)
            multi$joint <- list(stat = ifelse(use_sum, js, jstat), df = nk, p = jp, p_base = jp_model, fired = jfired, form = ifelse(use_sum, "sum", "model"),
                                status = ifelse(nk == 0, "not_applicable", ifelse(anyfail, "failed:spa_no_root", "ok")))
        } else multi$joint <- list(stat = jstat, df = nk, p = jp_model, p_base = jp_model, fired = NULL, form = "model", status = ifelse(nk == 0, "not_applicable", "ok"))
        multi$het <- list(stat = hstat, df = nk - 1, p = ifelse(nk > 1, stats::pchisq(hstat, pmax(nk - 1, 1), lower.tail = FALSE), NA_real_), fired = NULL,
                          status = ifelse(nk > 1, "ok", "not_applicable"))
        multi$het$p_base <- multi$het$p
        if (plan$acat) {
            psh <- ifelse(T1$shared$ok & !T1$shared$fail, T1$shared$p, NA_real_)
            fa <- T1$shared$fired | rowSums(vapply(seq_len(K), function(k) T1[[paste0("anc", k)]]$fired, logical(B)) |> matrix(B, K)) > 0
            pa <- eng_acat(cbind(psh, P1)); pj <- eng_acat(cbind(psh, multi$joint$p))
            bsh <- ifelse(T1$shared$ok, T1$shared$p_base, NA_real_); B1 <- vapply(seq_len(K), function(k) { x <- T1[[paste0("anc", k)]]; ifelse(x$ok, x$p_base, NA_real_) }, numeric(B)); dim(B1) <- c(B, K)
            multi$acat <- list(stat = NA_real_, df = NA_real_, p = pa, p_base = eng_acat(cbind(bsh, B1)), fired = fa, status = ifelse(is.na(pa), "not_applicable", "ok"))
            multi$primary <- list(stat = NA_real_, df = NA_real_, p = pj, p_base = eng_acat(cbind(bsh, jp_model)), fired = fa, status = ifelse(is.na(pj), "not_applicable", "ok"))
        }
        extra <- paste0(extra, ";bg_dropped=", K - nk)
    }
    # ---- (f) rules R2 / R3: exact refit at hits, Firth when the carrier events are few ----
    refit <- rep(FALSE, B); firth <- rep(FALSE, B)
    if (plan$firth && a$refit_p > 0) {
        pmin_v <- do.call(pmin, c(lapply(T1, function(x) ifelse(x$ok & !x$fail, x$p, 1)), if (la) list(ifelse(is.na(multi$joint$p), 1, multi$joint$p)), list(na.rm = TRUE)))
        for (v in which(testable & pmin_v < a$refit_p)) {
            XG <- XZ <- NULL; evmin <- NA_real_
            if (la && any(kdone[v, ])) { kk <- which(kdone[v, ]); XG <- vapply(Dk[kk], function(D) D[, v], numeric(n)); dim(XG) <- c(n, length(kk))
                zz <- which(zdone[v, ]); if (length(zz)) { XZ <- vapply(Hk[zz], function(H) H[, v], numeric(n)); dim(XZ) <- c(n, length(zz)) }
                evmin <- min(vapply(kk, function(k) T1[[paste0("anc", k)]]$ev[v], 0)) }
            ft <- tryCatch(exact_refit(st$refit, XZ, XG, G[, v], evmin, ev_tot[v], a$firth_events, ph = FALSE), error = function(e) e)
            if (inherits(ft, "error")) { extra[v] <- paste0(extra[v], ";refit_error=", gsub("[;=\t\n]", " ", substr(conditionMessage(ft), 1, 80))); next }
            bad <- c(if (!isTRUE(ft$total$ok)) "total", if (!is.null(ft$tractor) && !isTRUE(ft$tractor$ok)) "backgrounds")
            if (length(bad)) extra[v] <- paste0(extra[v], ";refit_failed=", paste(bad, collapse = "+"))
            put <- function(t, b, s, pv) { T1[[t]]$beta[v] <<- b; T1[[t]]$se[v] <<- s; T1[[t]]$refit_p[v] <<- pv }
            if (isTRUE(ft$total$ok)) { if (is.null(T1$total$refit_p)) T1$total$refit_p <- rep(NA_real_, B); put("total", ft$total$beta, ft$total$se, ft$total$p)
                refit[v] <- TRUE; firth[v] <- firth[v] | isTRUE(ft$total$firth) }
            if (!is.null(ft$tractor) && isTRUE(ft$tractor$ok)) {
                for (j in seq_along(kk)) { t <- paste0("anc", kk[j]); if (is.null(T1[[t]]$refit_p)) T1[[t]]$refit_p <- rep(NA_real_, B); put(t, ft$tractor$beta[j], ft$tractor$se[j], ft$tractor$p[j]) }
                if (is.null(multi$joint$refit_p)) multi$joint$refit_p <- rep(NA_real_, B)
                multi$joint$refit_p[v] <- stats::pchisq(ft$tractor$lr, length(kk), lower.tail = FALSE)
                refit[v] <- TRUE; firth[v] <- firth[v] | isTRUE(ft$tractor$firth)
            }
        }
    }
    # ---- rows ----
    vid <- ds$variants$variant_id[ix]
    rs <- if (plan$spa == "none") NA_integer_ else NULL; rf <- if (plan$firth) as.integer(firth) else NA_integer_; rr <- if (plan$firth) as.integer(refit) else NA_integer_
    rows <- list()
    for (t in names(T1)) {
        x <- T1[[t]]; ok <- x$ok & !x$fail
        p <- ifelse(ok, x$p, NA_real_); se <- x$se; note <- extra
        hasr <- !is.null(x$refit_p) & refit
        if (!is.null(x$refit_p)) { got <- !is.na(x$refit_p); note[got] <- paste0(note[got], ";p_refit=", format(signif(x$refit_p[got], 6), trim = TRUE))
            if (a$refit_replaces == "all") p[got & ok] <- x$refit_p[got & ok] }
        if (a$p_se && plan$spa != "none") { ch <- ok & x$fired & !(if (is.null(x$refit_p)) FALSE else !is.na(x$refit_p))   # SE that agrees with the corrected p (decision SP-4)
            if (any(ch)) { se[ch] <- se_from_p(x$beta[ch], p[ch], x$se[ch]); note[ch] <- paste0(note[ch], ";se=p") } }
        rows[[t]] <- ss_result(variant_id = vid, test = t, p = p, stratum = st$stratum, df = 1, beta = ifelse(x$ok, x$beta, NA_real_), se = ifelse(x$ok, se, NA_real_),
                               stat = ifelse(x$ok, x$z, NA_real_), p_base = ifelse(x$ok, x$p_base, NA_real_), n = n, mac = x$mac, mac_events = x$ev,
                               rule_spa = rs %||% as.integer(x$fired), rule_firth = rf, rule_refit = rr, rule_other = paste0(st$tag, note),
                               status = ifelse(ok, "ok", ifelse(x$fail & x$ok, "failed:spa_no_root", "not_applicable")))
    }
    for (t in names(multi)) {
        x <- multi[[t]]; ok <- x$status == "ok"; p <- ifelse(ok, x$p, NA_real_); note <- extra
        if (!is.null(x$refit_p)) { got <- !is.na(x$refit_p); note[got] <- paste0(note[got], ";p_refit=", format(signif(x$refit_p[got], 6), trim = TRUE))
            if (a$refit_replaces == "all") p[got & ok] <- x$refit_p[got & ok] }
        rows[[t]] <- ss_result(variant_id = vid, test = t, p = p, stratum = st$stratum, df = x$df, stat = x$stat, p_base = ifelse(ok, x$p_base, NA_real_), n = n, mac = mac,
                               mac_events = ev_tot, rule_spa = if (is.null(x$fired)) NA_integer_ else as.integer(x$fired), rule_firth = rf, rule_refit = rr,
                               rule_other = paste0(st$tag, note, if (t == "joint") paste0(";joint=", x$form)), status = x$status)
    }
    data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
}

# the trait-side saddlepoints of feature 'spa' (bin/tractor_model.R): fastSPA / SAIGE form for binary, SPACox form
# (empirical residuals) for time to event and quantitative. z comes from the model variance, so relatives enter once,
# through that variance (SAIGE's rescaling). NA when no saddlepoint was found.
.eng_trait_spa <- function(spa, g, z) {
    if (spa$method == "bernoulli") { gt <- as.numeric(qr.resid(spa$qr, spa$sw * as.numeric(g))) / spa$sw; cgf <- cgf_binom(gt, rep(1, length(gt)), spa$mu) }
    else { gt <- as.numeric(qr.resid(spa$qr, as.numeric(g))); cgf <- cgf_emp(gt, spa) }
    if (!(cgf$var > 0)) return(NA_real_)
    # the sum of the two tail areas can pass 1 by rounding when the score is at its mean (|z| ~ 1e-4, met only when
    # spa_cutoff is 0 and the saddlepoint runs on every variant): capped at 1, as the genotype-side saddlepoint does
    min(spa_two_sided(z * sqrt(cgf$var), cgf), 1)
}

# the genotype-side score of each 1-df test at theta = 0: mean, variance given the allele counts (independent haplotypes,
# and with the relatives' pairs), skewness. Whole-matrix arithmetic over people x variants.
.eng_test_weights <- function(t, la, Kb) if (!la || t %in% c("total", "shared")) rep(1, Kb) else as.numeric(seq_len(Kb) == as.integer(sub("anc", "", t)))
.eng_geno_stats <- function(st, T1, la, Kb, n, B, r, zs, Hk, AN1, AN2, Q1, Q2, af) {
    qk <- lapply(seq_len(Kb), function(k) if (is.null(af$arr)) matrix(af$base[, k], n, B, byrow = TRUE) else af$arr[[k]])
    Hv <- lapply(seq_len(Kb), function(k) Hk[[k]] * qk[[k]] * (1 - qk[[k]])); Hq <- lapply(seq_len(Kb), function(k) Hk[[k]] * qk[[k]])
    Hs <- lapply(seq_len(Kb), function(k) Hv[[k]] * (1 - 2 * qk[[k]]))
    bygrp <- af$groups == "bg"
    pp <- if (!is.null(st$pairs)) .eng_pair_priors(st$pairs, n, B, if (la) rbind(AN1, AN2) else NULL, st$share) else NULL
    QU <- if (!is.null(pp)) rbind(Q1, Q2) else NULL; BGU <- if (!is.null(pp) && la) rbind(AN1, AN2) else NULL
    out <- list()
    for (t in names(T1)) {
        cw <- .eng_test_weights(t, la, Kb); rho <- if (t == "total" || !la) r else zs
        m <- zz <- numeric(B); zg <- gg <- matrix(0, B, Kb); S <- array(0, c(B, Kb, 4))
        for (k in which(cw != 0 | !bygrp)) {
            if (cw[k] != 0) { m <- m + cw[k] * colSums(rho * Hq[[k]]); zz <- zz + cw[k]^2 * colSums(rho^2 * Hv[[k]]); zg[, k] <- cw[k] * colSums(rho * Hv[[k]])
                S[, k, 1] <- cw[k]^3 * colSums(rho^3 * Hs[[k]]); S[, k, 2] <- cw[k]^2 * colSums(rho^2 * Hs[[k]]); S[, k, 3] <- cw[k] * colSums(rho * Hs[[k]]) }
            gg[, k] <- colSums(Hv[[k]]); S[, k, 4] <- colSums(Hs[[k]])
        }
        dzz <- numeric(B); dzg <- dgg <- matrix(0, B, Kb)
        if (!is.null(pp)) {
            RW <- if (is.matrix(rho)) rho else matrix(rho, n, B)
            WU <- rbind(RW * matrix(cw[AN1], n, B), RW * matrix(cw[AN2], n, B))
            Om <- list(pp$w[[2]] + pp$w[[6]], pp$w[[3]] + pp$w[[7]], pp$w[[4]] + pp$w[[7]], pp$w[[5]] + pp$w[[6]])
            for (mi in 1:4) {
                ra <- pp$a[[pp$mm[[mi]][1]]]; rb <- pp$b[[pp$mm[[mi]][2]]]
                qs <- (QU[ra, , drop = FALSE] + QU[rb, , drop = FALSE]) / 2; ov <- Om[[mi]] * qs * (1 - qs)
                wa <- WU[ra, , drop = FALSE]; wb <- WU[rb, , drop = FALSE]
                dzz <- dzz + colSums(2 * ov * wa * wb)
                if (bygrp) { ga <- BGU[ra, , drop = FALSE]; for (k in seq_len(Kb)) { mk <- ga == k; dzg[, k] <- dzg[, k] + colSums(ov * (wa + wb) * mk); dgg[, k] <- dgg[, k] + colSums(2 * ov * mk) } }
                else { dzg[, 1] <- dzg[, 1] + colSums(ov * (wa + wb)); dgg[, 1] <- dgg[, 1] + colSums(2 * ov) }
            }
        }
        cond <- function(zz, zg, gg) if (bygrp) zz - rowSums(ifelse(gg > 1e-10, zg^2 / pmax(gg, 1e-300), 0)) else { g1 <- rowSums(gg); zz - ifelse(g1 > 1e-10, rowSums(zg)^2 / pmax(g1, 1e-300), 0) }
        var_ind <- cond(zz, zg, gg)
        var_rel <- if (is.null(pp)) var_ind else if (bygrp) cond(zz + dzz, zg + dzg, gg + dgg) else cond(zz + dzz, cbind(rowSums(zg) + dzg[, 1], matrix(0, B, Kb - 1L)), cbind(rowSums(gg) + dgg[, 1], matrix(0, B, Kb - 1L)))
        aa <- if (bygrp) ifelse(gg > 1e-10, zg / pmax(gg, 1e-300), 0) else matrix(ifelse(rowSums(gg) > 1e-10, rowSums(zg) / pmax(rowSums(gg), 1e-300), 0), B, Kb)
        k3 <- rowSums(S[, , 1] - 3 * aa * S[, , 2] + 3 * aa^2 * S[, , 3] - aa^3 * S[, , 4])
        out[[t]] <- list(s = T1[[t]]$U, mean = m, var_ind = var_ind, var_rel = var_rel, skew = k3 / pmax(var_ind, 1e-300)^1.5)
    }
    out
}
# the saddlepoint p of the (variant, test) pairs that rule R1 sent here, in chunks of columns
.eng_geno_spa <- function(st, cols, la, Kb, n, r, zs, AN1, AN2, Q1, Q2, af, Tk, alt) {
    bygrp <- af$groups == "bg"; G <- if (bygrp) Kb else 1L; P <- if (is.null(st$pairs)) 0L else st$pairs$P
    Tc <- max(1L, as.integer(min(floor(1.5e6 / (2 * n)), if (P > 0) floor(4e6 / (P * (G + 1L) * 4L)) else Inf)))
    out <- numeric(nrow(cols))
    for (ii in split(seq_len(nrow(cols)), ceiling(seq_len(nrow(cols)) / Tc))) {
        v <- cols$v[ii]; T <- length(ii)
        CW <- vapply(cols$test[ii], .eng_test_weights, numeric(Kb), la = la, Kb = Kb); dim(CW) <- c(Kb, T)   # Kb x T
        RW <- matrix(0, n, T); tot <- cols$test[ii] == "total" | !la
        if (any(tot)) RW[, tot] <- r
        if (any(!tot)) RW[, !tot] <- zs[, v[!tot], drop = FALSE]
        a1 <- AN1[, v, drop = FALSE]; a2 <- AN2[, v, drop = FALSE]
        cidx <- function(an) matrix(CW[cbind(as.vector(an), rep(seq_len(T), each = n))], n, T)
        W <- rbind(RW * cidx(a1), RW * cidx(a2)); Q <- rbind(Q1[, v, drop = FALSE], Q2[, v, drop = FALSE])
        BG <- if (la) rbind(a1, a2) else NULL
        ch <- eng_cgf_chunk(W, Q, if (bygrp) rbind(a1, a2) else NULL, G, if (bygrp) Tk[v, , drop = FALSE] else matrix(alt[v], T, 1L), BG = BG,
                            pairs = st$pairs, share = st$share, calibrate = !is.null(af$arr))
        out[ii] <- eng_spa_two_sided(ch, cols$s[ii], scale = cols$scale[ii])$p
    }
    out
}
