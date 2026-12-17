# simstudy/engine/today.R: ref.today.la, today's engine UNCHANGED (INTERFACES.md section 3.3)
# ---------------------------------------------------------------------------------------------------------------------
# ss_engine_today(ds, trait, mode, args) runs bin/tractor_model.R test_chunk() on ss_tractor_chunk(), with the defaults
# of bin/tractor_genesis_adapter.R: reference background = the first one, mac_min 10, saddlepoint 'retrospective' for
# time to event and 'bernoulli' for binary (none for quantitative), cutoff 2, joint refit and exact refit below 1e-4,
# Firth below 10 carrier events, validity floors MAC 20 / 1 event. No relatedness term (registry: relatives = none):
# that is what the adapter does when it is given no GRM.
# The null model, as in the adapter:
#   time to event            survival::coxph (Breslow ties) -> cox_ops()
#   quantitative / binary    GENESIS::fitNullModel -> genesis_ops() when GENESIS is installed. When it is NOT, the same
#                            fixed-effects null from lm() / glm() (without a GRM the GENESIS null is that regression),
#                            and every row says null=glm_equivalent in rule_other: NOT checked against GENESIS here.
# The adapter itself is a command-line script and cannot be sourced as a library, so its ~15 lines of null-model set-up
# are repeated here; the per-variant tests are bin/tractor_model.R's own code.
# args: rep (set by the runner), variants, mac_min, dosage, chunk (variants per test_chunk call, default 200).
# ---------------------------------------------------------------------------------------------------------------------
if (!exists("SS_ROOT")) stop("source simstudy/lib/ss_lib.R first (it defines SS_ROOT and SS_REPO)")
if (!exists("test_chunk", envir = globalenv())) sys.source(file.path(SS_REPO, "bin", "tractor_model.R"), envir = globalenv())

.today_null <- function(type, ph, X) {
    n <- nrow(X)
    if (type == "tte") {
        if (!ss_has_pkg("survival")) return(ss_status("not_installed", "R package survival"))
        fit <- survival::coxph(survival::Surv(ph$time, ph$event) ~ X, ties = "breslow")
        return(list(ops = cox_ops(ph$time, ph$event, as.numeric(fit$linear.predictors), X, strata = NULL), how = "coxph", mu = NULL))
    }
    fam <- if (type == "binary") stats::binomial() else stats::gaussian()
    if (ss_has_pkg("GENESIS") && ss_has_pkg("GWASTools") && ss_has_pkg("Biobase")) {
        ann <- data.frame(scanID = seq_len(n), y = ph$y, X, check.names = FALSE); names(ann)[-(1:2)] <- paste0("c", seq_len(ncol(X)))
        nm <- GENESIS::fitNullModel(GWASTools::ScanAnnotationDataFrame(ann), outcome = "y", covars = names(ann)[-(1:2)], cov.mat = NULL, family = fam, verbose = FALSE)
        lp <- nm$fit$linear.predictor
        return(list(ops = genesis_ops(nm, n), how = "genesis", mu = if (type == "binary") (if (!is.null(lp)) stats::plogis(as.numeric(lp)) else as.numeric(nm$fit$fitted.values)) else NULL))
    }
    X1 <- cbind(1, X); fit <- stats::glm.fit(X1, ph$y, family = fam); keep <- !is.na(fit$coefficients); X1 <- X1[, keep, drop = FALSE]
    mu <- as.numeric(fit$fitted.values)
    w <- if (type == "binary") mu * (1 - mu) else rep(1 / (sum((ph$y - mu)^2) / (n - ncol(X1))), n)
    WX <- w * X1; XWXi <- solve(crossprod(X1, WX))
    list(ops = list(type = "genesis", PY = (ph$y - mu) * (if (type == "binary") 1 else w),
                    proj_crossprod = function(D) { D <- as.matrix(D); crossprod(D, w * D) - crossprod(D, WX) %*% XWXi %*% crossprod(WX, D) }),
         how = "glm_equivalent", mu = if (type == "binary") mu else NULL)
}

ss_engine_today <- function(ds, trait, mode, args) {
    if (mode != "B") return(ss_status("not_applicable", "today's engine is the local-ancestry (mode B) model"))
    type <- SS_TRAITS[[trait]]; ph <- ss_pheno(ds, trait, args$rep %||% 1L); X <- as.matrix(ss_covariates(ds))
    X <- X[, apply(X, 2, stats::var) > 0, drop = FALSE]
    nul <- .today_null(type, ph, X); if (inherits(nul, "ss_status")) return(nul)
    ev <- if (type == "tte") ph$event else if (type == "binary") ph$y else NULL
    spa_method <- if (type == "tte") "retrospective" else if (type == "binary") "bernoulli" else "none"
    spa <- if (spa_method == "none") NULL else spa_prepare(spa_method, resid = nul$ops$PY, X = X, strata = NULL, mu = nul$mu, cutoff = 2)
    refit <- if (type == "tte") list(type = "cox", time = ph$time, event = ph$event, strata = NULL, X = X) else if (type == "binary") list(type = "binary", y = ph$y, X = X) else NULL
    exact <- refit %||% list(type = "gaussian", y = ph$y, X = X)
    opts <- test_opts(spa = spa, refit = refit, refit_p = 1e-4, firth_events = 10, events = ev, floor_mac = 20, floor_events = 1,
                      assoc_model = "tractor", total_only = FALSE, exact = exact, exact_p = 1e-4, exact_ph = type == "tte")
    idx <- if (is.null(args$variants)) c(ds$idx$null, ds$idx$causal) else if (is.character(args$variants)) match(args$variants, ds$variants$variant_id) else as.integer(args$variants)
    idx <- sort(unique(idx)); if (!length(idx) || anyNA(idx)) ss_stop("ss_engine_today: 'variants' must be variant ids or row numbers of the dataset")
    mac_min <- as.numeric(args$mac_min %||% 10); dosage <- toupper(as.character(args$dosage %||% FALSE)) %in% c("TRUE", "T", "1")
    anc <- ds$anc; K <- ds$K; csize <- as.integer(args$chunk %||% 200L)
    parts <- lapply(split(idx, ceiling(seq_along(idx) / csize)), function(ix) {
        tc <- test_chunk(ss_tractor_chunk(ds, ix, dosage = dosage), nul$ops, anc, anc[1], mac_min, NULL, opts)
        list(dt = tc$dt, status = tc$status)
    })
    d <- data.table::rbindlist(lapply(parts, `[[`, "dt"), use.names = TRUE, fill = TRUE); vstat <- unlist(lapply(parts, `[[`, "status"), use.names = FALSE)
    col <- function(nm) if (nm %in% names(d)) as.numeric(d[[nm]]) else rep(NA_real_, nrow(d))
    fired <- function(p, p0) as.integer(!is.na(p) & !is.na(p0) & p != p0)
    rm_ <- if ("REFIT_METHOD" %in% names(d)) as.character(d$REFIT_METHOD) else rep(NA_character_, nrow(d))
    jm <- if ("P_JOINT_METHOD" %in% names(d)) as.character(d$P_JOINT_METHOD) else rep(NA_character_, nrow(d))
    refit_f <- as.integer(!is.na(jm) & grepl("lrt", jm) & !grepl("^score", jm)); firth_f <- as.integer(!is.na(jm) & grepl("^firth", jm))
    if (type == "quantitative") refit_f <- firth_f <- NA_integer_
    note <- paste0("null=", nul$how, ";joint_method=", gsub("[;=\t]", " ", ifelse(is.na(jm), "na", jm)))
    stat_of <- function(p, extra = NULL) ifelse(vstat == "mac", "not_applicable", ifelse(is.na(p), if (is.null(extra)) "failed:no_p" else extra, "ok"))
    mk <- function(test, p, ...) ss_result(variant_id = d$ID, test = test, p = p, stratum = "ALL", n = col("N"), rule_firth = firth_f, rule_refit = refit_f, rule_other = note, ...)
    rows <- list(mk("total", col("P_TOTAL"), df = 1, beta = col("BETA_TOTAL"), se = col("SE_TOTAL"), stat = col("BETA_TOTAL") / col("SE_TOTAL"), p_base = col("P_TOTAL_NORMAL"),
                    mac = col("MAC_STRATUM"), mac_events = col("EV_CARRIER_TOTAL"), rule_spa = if (is.null(spa)) NA_integer_ else fired(col("P_TOTAL"), col("P_TOTAL_NORMAL")), status = stat_of(col("P_TOTAL"))))
    for (k in seq_len(K)) { a <- anc[k]; p <- col(paste0("P_", a))
        rows[[length(rows) + 1L]] <- mk(paste0("anc", k), p, df = 1, beta = col(paste0("BETA_", a)), se = col(paste0("SE_", a)), stat = col(paste0("Z_", a)), p_base = col(paste0("P_", a, "_NORMAL")),
                                        mac = col(paste0("MAC_", a)), mac_events = col(paste0("EV_CARRIER_", a)), rule_spa = if (is.null(spa)) NA_integer_ else fired(p, col(paste0("P_", a, "_NORMAL"))),
                                        status = stat_of(p, "not_applicable")) }
    rows[[length(rows) + 1L]] <- mk("joint", col("P_JOINT"), df = col("DF_JOINT"), stat = col("STAT_JOINT"), p_base = col("P_JOINT_SCORE"), mac = col("MAC_STRATUM"), rule_spa = NA_integer_, status = stat_of(col("P_JOINT"), "not_applicable"))
    rows[[length(rows) + 1L]] <- mk("het", col("P_HET"), df = col("DF_HET"), stat = col("Q_HET"), p_base = col("P_HET"), mac = col("MAC_STRATUM"), rule_spa = NA_integer_, status = stat_of(col("P_HET"), "not_applicable"))
    rows[[length(rows) + 1L]] <- mk("acat", col("P_JOINT_ACAT"), mac = col("MAC_STRATUM"), rule_spa = NA_integer_, status = stat_of(col("P_JOINT_ACAT"), "not_applicable"))
    out <- data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
    out[status != "ok", p := NA_real_]
    out
}
