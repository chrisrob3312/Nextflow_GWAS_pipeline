# simstudy/engine/null_model.R: component (a) the null model, and component (b) the variance of the score
# ---------------------------------------------------------------------------------------------------------------------
# (a) eng_null(type, y | time + event, X, grm, group, groupvar, backend, entry)
#     entry (time to event only): the entry time of each person (left truncation, counting-process risk sets); NULL or
#     all 0 = everyone at risk from time 0. Every Cox piece (fixed fit, fallback frailty fit, coxme, the information
#     operator of the score variance) uses the same (entry, exit] risk sets.
#     One model form for the three trait types, the relatedness term always in:
#       quantitative   y = X a + b + e,       b ~ N(0, tau Psi),  e_i ~ N(0, s2[group_i])  (one s2 unless groupvar)
#       binary         logit P(y = 1) = X a + b                     (penalised quasi-likelihood, as GMMAT / GENESIS)
#       tte            hazard = h0(t) exp(X a + b)                  (Cox frailty; see 'backend')
#     Psi = the GRM (2 x kinship). When no two analysed people are related (Psi diagonal) the variance of b cannot be told
#     from the residual variance, so the term drops out and the fit is the ordinary lm / glm / coxph fit: tau = 0,
#     relatedness = "none". Nothing is switched by the user.
#     backend:
#       "fallback"  this file's own fitter in plain R + Matrix (average-information REML; for binary and Cox the
#                   working-response iteration; for Cox the Poisson form with the Breslow baseline updated at every
#                   step, which is how GATE fits its frailty model). It exists so that the engine runs where GENESIS /
#                   coxme are not installed. It is NOT GENESIS and NOT coxme; the value's $backend says which ran.
#       "coxme"     (tte) coxme::coxme for tau and b (the repository's choice, bin/tractor_genesis_adapter.R); needs coxme.
#       "genesis"   (quantitative, binary) GENESIS::fitNullModel; needs GENESIS.
#       "auto"      coxme / genesis when installed, else fallback.
#     Value: list(type, n, r (the score residual: U = G'r), eta, mu, w, tau, s2, beta, blup, X1 (the design used),
#                 Psi, comp, relatedness, backend, converged, iter, cox (the Breslow parts), group)
# (b) eng_projector(nul, variance): a function A -> P A for an n x B matrix A, so that Var(A'r) = A'PA.
#       "model"   the mixed-model variance: Sigma^-1 projected on the covariates, Sigma = W^-1 + tau Psi
#                 (GENESIS's g'Pg). For Cox it is the GATE-style form of PACKAGE_SPEC 3.2:
#                 M = (I + tau W Psi)^-1 W, P = M - M X (X'MX)^-1 X'M, W the Cox (Breslow) information over people.
#       "plain"   the same with tau = 0 in the variance (W projected on the covariates): what a fixed-effects score
#                 test uses, and what today's engine uses for Cox with a coxme null.
#     Per-ancestry-group residual variance is not a separate branch: it is W = 1 / s2[group] of the quantitative null.
#     With tau = 0 "model" and "plain" are the same function.
# ---------------------------------------------------------------------------------------------------------------------

.eng_xtx_inv <- function(M) { M <- (M + t(M)) / 2; tryCatch(chol2inv(chol(M)), error = function(e) ginv_sym(M)) }

# keep the covariate columns that are not constant and not collinear (a stratum of one ancestry has constant qhat_k)
eng_clean_design <- function(X, intercept = TRUE) {
    X <- as.matrix(X); n <- nrow(X)
    if (ncol(X)) { v <- apply(X, 2, stats::var); X <- X[, is.finite(v) & v > 1e-12, drop = FALSE] }
    X1 <- if (intercept) cbind(`(Intercept)` = 1, X) else X
    if (ncol(X1)) { q <- qr(X1, tol = 1e-9); X1 <- X1[, q$pivot[seq_len(q$rank)], drop = FALSE] }
    X1
}

# --- the Cox (Breslow) quantities at a linear predictor eta ---------------------------------------------------------
# eng_cox_parts(time, event, eta, entry): baseline, expected counts mu_i = exp(eta_i) (Lambda0(t_i) - Lambda0(entry_i)),
# martingale residuals, and what the information operator needs. Counting-process risk sets: person i is at risk at an
# event time u when entry_i < u <= t_i (entry = NULL or 0: everyone from time 0; left truncation otherwise).
# W = diag(mu) - C C' with C[i, j] = w_i 1(i at risk at u_j) sqrt(d_j) / S0_j over the distinct event times u_j (d_j
# events, S0_j = sum of w over the risk set). cj_i / ej_i = the number of event times <= t_i / <= entry_i, so i is at
# risk at u_j exactly when ej_i < j <= cj_i.
eng_cox_parts <- function(time, event, eta, entry = NULL) {
    n <- length(time); w <- exp(eta - max(eta))                            # scale-free: mu does not depend on the scale
    ut <- sort(unique(time[event == 1])); J <- length(ut)
    if (!J) stop("eng_cox_parts: no event")
    d <- tabulate(match(time[event == 1], ut), J)
    cj <- findInterval(time, ut)
    ej <- if (is.null(entry) || !any(entry > 0)) integer(n) else findInterval(entry, ut)
    if (any(ej > cj)) stop("eng_cox_parts: an entry time is after the exit time")
    cp <- list(n = n, w = w, cj = cj, ej = ej, d = d, J = J, entry = !all(ej == 0L))
    cp$S0 <- as.numeric(.eng_cox_rs(cp, matrix(w, n, 1L)))
    if (any(!(cp$S0 > 0))) stop("eng_cox_parts: an event time with nobody at risk")
    Lam <- c(0, cumsum(d / cp$S0))
    cp$mu <- w * (Lam[cj + 1L] - Lam[ej + 1L]); cp$mart <- event - cp$mu; cp$events <- sum(event == 1)
    cp
}
# sums over each event time's risk set: J x B, row j = sum over the people at risk at u_j of V
.eng_cox_rs <- function(cp, V) {
    V <- as.matrix(V); J <- cp$J
    acc <- function(idx) { M <- matrix(0, J + 1L, ncol(V)); r <- rowsum(V, idx); M[as.integer(rownames(r)) + 1L, ] <- r
        eng_colcumsum(M[(J + 1L):1, , drop = FALSE])[(J + 1L):1, , drop = FALSE] }   # row j + 1: sum over idx >= j
    out <- acc(cp$cj)[-1L, , drop = FALSE]
    if (cp$entry) out <- out - acc(cp$ej)[-1L, , drop = FALSE]
    out
}
# W A for an n x B matrix A
eng_cox_W <- function(cp, A) {
    A <- as.matrix(A)
    S1 <- .eng_cox_rs(cp, cp$w * A)                                         # J x B
    cum <- rbind(0, eng_colcumsum(S1 * (cp$d / cp$S0^2)))
    Lam <- c(0, cumsum(cp$d / cp$S0))
    cp$w * ((Lam[cp$cj + 1L] - Lam[cp$ej + 1L]) * A - (cum[cp$cj + 1L, , drop = FALSE] - cum[cp$ej + 1L, , drop = FALSE]))
}
eng_cox_C <- function(cp) {
    jj <- seq_len(cp$J)
    C <- (outer(cp$cj, jj, ">=") & outer(cp$ej, jj, "<")) * cp$w
    sweep(C, 2, sqrt(cp$d) / cp$S0, `*`)
}

# --- Sigma^-1 = Wh (I + tau Wh Psi Wh)^-1 Wh as a sparse matrix (Wh = sqrt(w); works with w = 0) ---------------------
eng_sigma_inv <- function(w, tau, Psi, comp) {
    n <- length(w)
    if (is.null(Psi) || tau <= 0) return(Matrix::Diagonal(n, x = w))
    wh <- sqrt(w); D <- Matrix::Diagonal(n, x = wh)
    Mm <- Matrix::Diagonal(n) + tau * (D %*% Psi %*% D)
    Mi <- eng_blockinv(Matrix::forceSymmetric(Mm), comp)
    Matrix::forceSymmetric(D %*% Mi %*% D)
}
.eng_dense <- function(M) { M <- as.matrix(M); dimnames(M) <- NULL; M }

# --- fixed-effects fits (the limit when nobody is related) ------------------------------------------------------------
.eng_fit_fixed <- function(type, y, time, event, X1, entry = NULL) {
    n <- nrow(X1)
    if (type == "quantitative") {
        f <- stats::lm.fit(X1, y); eta <- as.numeric(X1 %*% f$coefficients); s2 <- sum((y - eta)^2) / (n - ncol(X1))
        return(list(beta = f$coefficients, eta = eta, mu = eta, w = rep(1 / s2, n), s2 = s2, converged = TRUE, iter = 1L))
    }
    if (type == "binary") {
        f <- suppressWarnings(stats::glm.fit(X1, y, family = stats::binomial()))
        mu <- as.numeric(f$fitted.values); eta <- as.numeric(f$linear.predictors)
        return(list(beta = f$coefficients, eta = eta, mu = mu, w = mu * (1 - mu), s2 = NA_real_, converged = isTRUE(f$converged), iter = f$iter))
    }
    if (ncol(X1)) {
        f <- if (is.null(entry)) survival::coxph(survival::Surv(time, event) ~ X1, ties = "breslow")
             else survival::coxph(survival::Surv(entry, time, event) ~ X1, ties = "breslow")
        b <- stats::coef(f); eta <- as.numeric(X1 %*% b)
        conv <- (f$iter %||% 0) < survival::coxph.control()$iter.max
    } else { b <- numeric(0); eta <- rep(0, n); conv <- TRUE; f <- list(iter = 0L) }
    list(beta = b, eta = eta, converged = conv, iter = f$iter %||% 0L, s2 = NA_real_)
}

# --- quantitative: average-information REML, V = tau Psi + diag(s2[group]) ---------------------------------------------
.eng_fit_lmm <- function(y, X1, Psi, comp, gidx, maxit = 100, tol = 1e-7) {
    n <- length(y); G <- max(gidx); has_re <- !is.null(Psi)
    r0 <- stats::lm.fit(X1, y)$residuals; v0 <- sum(r0^2) / (n - ncol(X1))
    s2 <- rep(v0 * (if (has_re) 0.7 else 1), G); tau <- if (has_re) 0.3 * v0 else 0
    ind <- lapply(seq_len(G), function(g) as.numeric(gidx == g))
    conv <- FALSE; it <- 0L; fixed_tau <- !has_re
    parts <- function(s2, tau) {
        Si <- eng_sigma_inv(1 / s2[gidx], if (fixed_tau) 0 else tau, Psi, comp)
        SiX <- .eng_dense(Si %*% X1); XSXi <- .eng_xtx_inv(crossprod(X1, SiX))
        beta <- as.numeric(XSXi %*% crossprod(SiX, y)); Py <- as.numeric(Si %*% (y - X1 %*% beta))
        P <- function(v) { a <- as.numeric(Si %*% v); a - as.numeric(SiX %*% (XSXi %*% crossprod(SiX, v))) }
        # restricted log-likelihood (up to a constant), for the step-halving
        Vm <- Matrix::Diagonal(n, x = s2[gidx]); if (!fixed_tau && tau > 0) Vm <- Vm + tau * Psi
        ldV <- as.numeric(Matrix::determinant(Matrix::forceSymmetric(Vm), logarithm = TRUE)$modulus)
        ll <- -0.5 * (ldV - as.numeric(determinant(XSXi, logarithm = TRUE)$modulus) + sum((y - X1 %*% beta) * Py))
        list(Si = Si, SiX = SiX, XSXi = XSXi, beta = beta, Py = Py, P = P, ll = ll)
    }
    cur <- parts(s2, tau)
    for (it in seq_len(maxit)) {
        comps <- c(if (!fixed_tau) list(list(mult = function(v) as.numeric(Psi %*% v), tr = function() sum(cur$Si * Psi) - sum(cur$XSXi * crossprod(cur$SiX, .eng_dense(Psi %*% cur$SiX))))),
                   lapply(seq_len(G), function(g) list(mult = function(v) ind[[g]] * v,
                                                        tr = function() sum(Matrix::diag(cur$Si)[gidx == g]) - sum(cur$XSXi * crossprod(cur$SiX, ind[[g]] * cur$SiX)))))
        VPy <- lapply(comps, function(cc) cc$mult(cur$Py)); PVPy <- lapply(VPy, cur$P)
        sc <- vapply(seq_along(comps), function(j) 0.5 * (sum(cur$Py * VPy[[j]]) - comps[[j]]$tr()), 0)
        AI <- 0.5 * outer(seq_along(comps), seq_along(comps), Vectorize(function(a, b) sum(VPy[[a]] * PVPy[[b]])))
        step <- tryCatch(solve(AI, sc), error = function(e) as.numeric(ginv_sym(AI) %*% sc))
        th <- c(if (!fixed_tau) tau, s2); ok <- FALSE
        for (h in 0:25) {
            new <- th + step / 2^h
            if (!fixed_tau && new[1] < 0) new[1] <- 0
            if (any(new[(1 + !fixed_tau):length(new)] <= 1e-10 * v0)) next
            nt <- if (fixed_tau) 0 else new[1]; ns <- new[(1 + !fixed_tau):length(new)]
            cand <- tryCatch(parts(ns, nt), error = function(e) NULL)
            if (!is.null(cand) && is.finite(cand$ll) && cand$ll >= cur$ll - 1e-10 * abs(cur$ll)) { ok <- TRUE; break }
        }
        if (!ok) { conv <- TRUE; break }                      # no uphill step: at the optimum to numerical precision
        delta <- max(abs(new - th)) / max(v0, 1e-12); gain <- cand$ll - cur$ll
        tau <- nt; s2 <- ns; cur <- cand
        if (delta < tol || abs(gain) < 1e-9 * (1 + abs(cur$ll))) { conv <- TRUE; break }
    }
    blup <- if (!fixed_tau && tau > 0) tau * as.numeric(Psi %*% cur$Py) else rep(0, n)
    eta <- as.numeric(X1 %*% cur$beta)
    list(beta = cur$beta, eta = eta + blup, mu = eta + blup, w = 1 / s2[gidx], s2 = s2, tau = tau, r = cur$Py, blup = blup, converged = conv, iter = it)
}

# --- binary and Cox: working-response iteration with one AI-REML step for tau at every pass ----------------------------
.eng_fit_pql <- function(type, y, time, event, X1, Psi, comp, start, tau0 = NULL, fix_tau = FALSE, maxit = 100, tol = 1e-6, entry = NULL) {
    n <- nrow(X1); q0 <- ncol(X1)
    # Cox: the level of the linear predictor belongs to the baseline hazard. A working intercept carries it, so that the
    # random effects do not have to (without it the iteration creeps: about 100 passes instead of about 10). It is not
    # a coefficient of the model and is dropped from 'beta'.
    if (type == "tte") X1 <- cbind(`(level)` = 1, X1)
    q <- ncol(X1); eta <- start$eta; beta <- start$beta
    tau <- tau0 %||% 0.2; b <- rep(0, n); conv <- FALSE; it <- 0L
    for (it in seq_len(maxit)) {
        if (type == "binary") { mu <- stats::plogis(eta); w <- mu * (1 - mu); res <- y - mu }
        else { cp <- eng_cox_parts(time, event, eta, entry); mu <- cp$mu; w <- mu; res <- cp$mart }
        wh <- sqrt(w); whY <- wh * eta + ifelse(w > 0, res / wh, 0)          # Wh x working response, finite at w = 0
        D <- Matrix::Diagonal(n, x = wh)
        Mi <- if (tau > 0) eng_blockinv(Matrix::forceSymmetric(Matrix::Diagonal(n) + tau * (D %*% Psi %*% D)), comp) else Matrix::Diagonal(n)
        Si <- Matrix::forceSymmetric(D %*% Mi %*% D)
        SiY <- wh * as.numeric(Mi %*% whY)
        if (q) { SiX <- .eng_dense(Si %*% X1); XSXi <- .eng_xtx_inv(crossprod(X1, SiX)); beta_n <- as.numeric(XSXi %*% crossprod(X1, SiY)) }
        else { SiX <- matrix(0, n, 0); XSXi <- matrix(0, 0, 0); beta_n <- numeric(0) }
        PY <- SiY - as.numeric(SiX %*% beta_n)
        tau_n <- tau
        if (!fix_tau) {
            PsiPY <- as.numeric(Psi %*% PY)
            P <- function(v) { a <- as.numeric(Si %*% v); if (q) a - as.numeric(SiX %*% (XSXi %*% crossprod(SiX, v))) else a }
            trP <- sum(Si * Psi) - if (q) sum(XSXi * crossprod(SiX, .eng_dense(Psi %*% SiX))) else 0
            sc <- 0.5 * (sum(PY * PsiPY) - trP); ai <- 0.5 * sum(PsiPY * P(PsiPY))
            tau_n <- if (ai > 0) tau + sc / ai else tau
            if (!is.finite(tau_n)) tau_n <- tau
            if (tau_n < 0) tau_n <- if (tau > 1e-6) tau / 4 else 0          # shrink towards 0; a second negative step lands on 0
            tau_n <- min(tau_n, 10 * max(tau, 0.1))
        }
        b_n <- tau_n * as.numeric(Psi %*% PY)
        eta_n <- as.numeric(X1 %*% beta_n) + b_n
        delta <- max(abs(eta_n - eta)) + abs(tau_n - tau)
        # damp the linear predictor a little: the working weights of a sparse trait move fast
        eta <- if (it > 30) 0.5 * (eta + eta_n) else eta_n
        beta <- beta_n; b <- b_n; tau <- tau_n
        if (delta < tol) { conv <- TRUE; break }
    }
    if (type == "binary") { mu <- stats::plogis(eta); w <- mu * (1 - mu); res <- y - mu; cp <- NULL }
    else { cp <- eng_cox_parts(time, event, eta, entry); mu <- cp$mu; w <- mu; res <- cp$mart }
    if (type == "tte") beta <- beta[-1L]
    list(beta = beta, eta = eta, mu = mu, w = w, tau = tau, r = res, blup = b, converged = conv, iter = it, cox = cp, s2 = NA_real_)
}

eng_null <- function(type = c("quantitative", "binary", "tte"), y = NULL, time = NULL, event = NULL, X = NULL, grm = NULL,
                     group = NULL, groupvar = FALSE, backend = c("auto", "fallback", "coxme", "genesis"), min_tau = 1e-6, entry = NULL) {
    type <- match.arg(type); backend <- match.arg(backend)
    if (type != "tte" || (!is.null(entry) && !any(entry > 0))) entry <- NULL   # entry (left truncation) is for time to event only
    if (!is.null(entry) && (length(entry) != length(time) || anyNA(entry) || any(entry >= time))) stop("eng_null: entry must be below the exit time for everyone")
    n <- if (type == "tte") length(time) else length(y)
    X <- if (is.null(X)) matrix(0, n, 0) else as.matrix(X)
    if (nrow(X) != n) stop("eng_null: X has ", nrow(X), " rows, the trait ", n)
    X1 <- eng_clean_design(X, intercept = type != "tte")
    # the relatedness term: Psi with its families; NULL when nobody is related
    Psi <- NULL; comp <- seq_len(n); relatedness <- "none"
    if (!is.null(grm)) {
        if (!identical(dim(grm), c(n, n))) stop("eng_null: the GRM must be ", n, " x ", n)
        Psi <- Matrix::forceSymmetric(methods::as(methods::as(grm, "CsparseMatrix"), "generalMatrix"))
        tp <- Matrix::summary(methods::as(Psi, "generalMatrix")); off <- tp$i < tp$j & tp$x != 0
        if (any(off)) { comp <- eng_components(tp$i[off], tp$j[off], n); relatedness <- sprintf("pairs=%d;families=%d", sum(off), sum(tabulate(comp) > 1L)) }
        else Psi <- NULL
    }
    gidx <- rep(1L, n); glev <- "ALL"
    if (type == "quantitative" && groupvar) {
        if (is.null(group)) stop("eng_null: groupvar needs 'group'")
        glev <- sort(unique(as.character(group))); gidx <- match(as.character(group), glev)
        small <- tabulate(gidx, length(glev)) < 10L                          # a group of under 10 people has no variance of its own
        if (any(small)) { big <- which.max(tabulate(gidx, length(glev))); gidx[gidx %in% which(small)] <- big
            keep <- sort(unique(gidx)); glev <- glev[keep]; gidx <- match(gidx, keep) }
    }
    fx <- .eng_fit_fixed(type, y, time, event, X1, entry)
    used <- "fixed effects (nobody related)"; fit <- NULL
    if (type == "quantitative") {
        if (!is.null(Psi) || max(gidx) > 1L) {
            if (backend == "genesis") stop("eng_null: the GENESIS backend is not wired for the engine yet; use backend = 'auto' or 'fallback'")
            fit <- .eng_fit_lmm(y, X1, Psi, comp, gidx); used <- "fallback AI-REML (plain R + Matrix; not GENESIS)"
        } else fit <- list(beta = fx$beta, eta = fx$eta, mu = fx$mu, w = fx$w, s2 = fx$s2, tau = 0, blup = rep(0, n),
                           r = (y - fx$eta) / fx$s2, converged = TRUE, iter = 1L)
    } else if (is.null(Psi)) {
        if (type == "binary") fit <- c(fx, list(tau = 0, blup = rep(0, n), r = y - fx$mu))
        else { cp <- eng_cox_parts(time, event, fx$eta, entry); fit <- c(fx, list(mu = cp$mu, w = cp$mu, tau = 0, blup = rep(0, n), r = cp$mart, cox = cp)) }
    } else {
        want_coxme <- type == "tte" && (backend == "coxme" || (backend == "auto" && requireNamespace("coxme", quietly = TRUE)))
        if (backend == "coxme" && !requireNamespace("coxme", quietly = TRUE)) stop("eng_null: backend = 'coxme' but coxme is not installed")
        if (backend == "genesis") stop("eng_null: the GENESIS backend is not wired for the engine yet; use backend = 'auto' or 'fallback'")
        if (want_coxme) {
            # tau and b from coxme (Breslow ties, the GRM as given), as bin/tractor_genesis_adapter.R; then the same pieces
            ids <- paste0("i", seq_len(n)); Kd <- as.matrix(Psi); dimnames(Kd) <- list(ids, ids)
            dd <- data.frame(time = time, event = event, entry = if (is.null(entry)) 0 else entry, id = ids, stringsAsFactors = FALSE)
            if (ncol(X1)) { colnames(X1) <- paste0("x", seq_len(ncol(X1))); dd <- cbind(dd, X1) }
            f <- stats::as.formula(paste(if (is.null(entry)) "survival::Surv(time, event) ~" else "survival::Surv(entry, time, event) ~", paste(c(colnames(X1), "(1 | id)"), collapse = " + ")))
            cm <- coxme::coxme(f, data = dd, ties = "breslow", varlist = coxme::coxmeMlist(list(Kd), rescale = FALSE))
            tau <- as.numeric(coxme::VarCorr(cm)[[1]])[1]
            b <- as.numeric(coxme::ranef(cm)[[1]][ids]); beta <- as.numeric(coxme::fixef(cm))
            eta <- (if (ncol(X1)) as.numeric(X1 %*% beta) else 0) + b; eta <- eta - mean(eta)
            cp <- eng_cox_parts(time, event, eta, entry)
            fit <- list(beta = beta, eta = eta, mu = cp$mu, w = cp$mu, tau = tau, r = cp$mart, blup = b, converged = TRUE, iter = NA_integer_, cox = cp, s2 = NA_real_)
            used <- "coxme (frailty on the GRM as given, Breslow ties)"
        } else {
            fit <- .eng_fit_pql(type, y, time, event, X1, Psi, comp, fx, entry = entry)
            used <- if (type == "tte") "fallback Cox frailty (Poisson working model, Breslow baseline, AI-REML; plain R + Matrix; not coxme)"
                    else "fallback logistic mixed model (PQL, AI-REML; plain R + Matrix; not GENESIS)"
        }
    }
    tau <- fit$tau %||% 0
    if (tau < min_tau) tau <- 0
    out <- list(type = type, n = n, r = as.numeric(fit$r), eta = fit$eta, mu = fit$mu, w = fit$w, tau = tau, s2 = fit$s2, s2_groups = glev,
                beta = fit$beta, blup = fit$blup %||% rep(0, n), X1 = X1, Psi = Psi, comp = comp, relatedness = relatedness,
                backend = used, converged = isTRUE(fit$converged), iter = fit$iter, cox = fit$cox, gidx = gidx,
                y = y, time = time, event = event, entry = entry)
    class(out) <- "eng_null"
    out
}

# (b) the variance of the score ------------------------------------------------------------------------------------------
eng_projector <- function(nul, variance = c("model", "plain")) {
    variance <- match.arg(variance)
    n <- nul$n; X1 <- nul$X1; q <- ncol(X1)
    tau <- if (variance == "plain" || is.null(nul$Psi)) 0 else nul$tau
    if (nul$type != "tte") {
        Si <- eng_sigma_inv(nul$w, tau, nul$Psi, nul$comp)
        SiX <- .eng_dense(Si %*% X1); XSXi <- .eng_xtx_inv(crossprod(X1, SiX))
        return(function(A) { A <- as.matrix(A); SA <- .eng_dense(Si %*% A); SA - SiX %*% (XSXi %*% crossprod(SiX, A)) })
    }
    cp <- nul$cox
    Mop <- if (tau <= 0) function(A) eng_cox_W(cp, A) else {
        # Woodbury on W = D - C C':  (I + tau W Psi)^-1 = N^-1 + tau N^-1 C (I - tau (Psi C)' N^-1 C)^-1 (Psi C)' N^-1,
        # N = I + tau D Psi, N^-1 v = v - tau SiD (Psi v), SiD = (D^-1 + tau Psi)^-1
        SiD <- eng_sigma_inv(cp$mu, tau, nul$Psi, nul$comp); Psi <- nul$Psi
        Ninv <- function(A) A - tau * .eng_dense(SiD %*% (Psi %*% A))
        C <- eng_cox_C(cp); PsiC <- .eng_dense(Psi %*% C); NC <- Ninv(C)
        H <- solve(diag(cp$J) - tau * crossprod(PsiC, NC))
        NCH <- tau * (NC %*% H)
        function(A) { NA_ <- Ninv(eng_cox_W(cp, A)); NA_ + NCH %*% crossprod(PsiC, NA_) }
    }
    if (!q) return(function(A) Mop(as.matrix(A)))
    MX <- Mop(X1); XMXi <- .eng_xtx_inv(crossprod(X1, MX))
    function(A) { A <- as.matrix(A); MA <- Mop(A); MA - MX %*% (XMXi %*% crossprod(MX, A)) }
}
