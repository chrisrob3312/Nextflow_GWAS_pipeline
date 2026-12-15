#!/usr/bin/env Rscript
# ============================================================================
# sim_tractor.R: null calibration of the local-ancestry (Tractor) model: P_TOTAL, P_<anc>, P_JOINT
# ============================================================================
#   Rscript tests/sim/sim_tractor.R <trait: survival|binary> <n> <event_or_case_rate> <base_maf> <n_variants> <out.rds> [seed] [n_refit_all]
# Three-way admixed cohort like a Latino stratum: global ancestry ~ Dirichlet(4.5 AMR, 4.5 EUR, 1 AFR)
# (means 0.45 / 0.45 / 0.10); every haplotype's local ancestry drawn from its person's global proportions.
# The outcome depends on global AMR ancestry (log HR / log OR 1.0 per unit, as AMR ancestry and relapse,
# Yang 2011) and x2 ~ N(0,1); the null adjusts for the global AMR and AFR proportions and x2. Per variant,
# each background's ALT frequency is base_maf times 1/3, 1 or 3 (independently): rare on one background,
# less rare on another. Null: no dose effect. Every statistic and correction is bin/tractor_model.R's
# (spa_p1, joint_refit, acat); the Breslow / logistic information is vectorised over a block of variants.
# MAC gate 5 (below the pipeline's 10) so that the validity floor can be read off by MAC.
args <- commandArgs(TRUE)
trait <- args[1]; n <- as.integer(args[2]); er <- as.numeric(args[3]); m0 <- as.numeric(args[4]); nv <- as.numeric(args[5])
out <- args[6]; seed <- if (length(args) >= 7) as.integer(args[7]) else 1L; n_all <- if (length(args) >= 8) as.integer(args[8]) else 0L
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "sim_common.R"))
set.seed(seed)
anc <- c("EUR", "AFR", "AMR")
gp <- { g <- cbind(rgamma(n, 4.5), rgamma(n, 1), rgamma(n, 4.5)); g / rowSums(g) }; colnames(gp) <- anc
X <- cbind(amr = gp[, "AMR"], afr = gp[, "AFR"], x2 = rnorm(n))
lp <- 1.0 * gp[, "AMR"] + 0.3 * X[, "x2"]
if (trait == "survival") {
    t_ev <- rexp(n, 0.1 * exp(lp)); u <- runif(n); cmax <- censor_for_rate(t_ev, er, u)
    time <- pmin(t_ev, cmax * u); event <- as.integer(t_ev <= cmax * u)
    cn <- cox_null(time, event, X); R <- cn$m
    spa <- spa_prepare("retrospective", resid = R, cutoff = 2)
    spa_cmp <- spa_prepare("empirical", resid = R, X = X, cutoff = 2)      # SPACox, for the total-dose test only (comparison)
    rd <- list(type = "cox", time = time, event = event, strata = NULL, X = X)
} else {
    b0 <- uniroot(function(b) mean(plogis(b + lp)) - er, c(-20, 20))$root
    event <- rbinom(n, 1, plogis(b0 + lp))
    gl <- glm(event ~ X, family = binomial()); mu <- fitted(gl); R <- event - mu; W <- mu * (1 - mu)
    X1 <- cbind(1, X)
    spa <- spa_prepare("bernoulli", resid = R, X = X, mu = mu, cutoff = 2)
    spa_cmp <- NULL
    rd <- list(type = "binary", y = event, X = X)
}
opts <- test_opts(spa = spa, refit = rd, refit_p = 1e-4, firth_events = 10, events = event, floor_mac = 20, floor_events = 5)
cols <- c("LA_AFR", "LA_AMR", "Dose_EUR", "Dose_AFR", "Dose_AMR")
block_MU <- function(D) if (trait == "survival") block_MU_cox(cn, D) else block_MU_logit(R, W, X1, D)
B <- 4000L; done <- 0; one <- list(); jnt <- list(); allrf <- list(); t0 <- Sys.time()
while (done < nv) {
    # local ancestry of each haplotype from its person's global proportions
    hapanc <- function() { u <- matrix(runif(n * B), n, B); c1 <- gp[, 1]; c2 <- gp[, 1] + gp[, 2]; 1L + (u > c1) + (u > c2) }
    a1 <- hapanc(); a2 <- hapanc()
    qv <- matrix(m0 * sample(c(1/3, 1, 3), 3 * B, TRUE), B, 3)     # per-variant ALT frequency on EUR, AFR, AMR
    al1 <- matrix(rbinom(n * B, 1, qv[cbind(rep(1:B, each = n), as.vector(a1))]), n, B)
    al2 <- matrix(rbinom(n * B, 1, qv[cbind(rep(1:B, each = n), as.vector(a2))]), n, B)
    hap <- lapply(1:3, function(k) (a1 == k) + (a2 == k)); dose <- lapply(1:3, function(k) al1 * (a1 == k) + al2 * (a2 == k))
    D <- list(hap[[2]], hap[[3]], dose[[1]], dose[[2]], dose[[3]])
    mu_ <- block_MU(D)
    for (v in seq_len(B)) {
        dv <- setNames(lapply(1:3, function(k) dose[[k]][, v]), anc); hv <- setNames(lapply(1:3, function(k) hap[[k]][, v]), anc)
        # the pipeline's own per-variant test would refit M here; we pass M through a null_ops stub
        Mv <- mu_$M[v, , ]; Uv <- mu_$U[v, ]; dimnames(Mv) <- list(cols, cols); names(Uv) <- cols
        # (an unnamed one-column design is total_dose_test's G = the summed doses: its information is the dose block's sum)
        stub <- list(PY = R, proj_crossprod = function(Dk) if (is.null(colnames(Dk))) matrix(sum(Mv[3:5, 3:5]), 1, 1) else Mv[colnames(Dk), colnames(Dk), drop = FALSE])
        r <- test_variant_tractor(hv[c("AFR", "AMR")], dv, hv, stub, anc, "EUR", mac_min = 5, opts = opts)
        if (r$status != "ok") next
        for (a in c("TOTAL", anc)) {
            t <- if (a == "TOTAL") r$total else r$marginal[[a]]
            if (is.na(t$p)) next
            mc <- if (a == "TOTAL") r$mac_stratum else r$mac[[a]]
            p_cmp <- if (a == "TOTAL" && !is.null(spa_cmp)) spa_p1(spa_cmp, t$U, t$V, g = Reduce(`+`, dv))$p else NA_real_
            one[[length(one) + 1]] <- c(test = match(a, c("TOTAL", anc)), mac = mc, ev = unname(t$ev), z = unname(if (a == "TOTAL") t$beta / t$se else t$z),
                                         p_normal = t$p_normal, p_spa = t$p, p_emp = p_cmp)
        }
        jr <- r$joint; p_ml <- p_f <- NA
        if (jr$df >= 2 && !is.na(jr$p_score) && jr$p_score < 1e-4) {   # both refits for the screened variants
            tst <- names(which(!is.na(sapply(r$marginal, `[[`, "beta"))))
            Z <- cbind(LA_AFR = hv$AFR, LA_AMR = hv$AMR); Gd <- do.call(cbind, dv[tst])
            p_ml <- joint_refit(rd, Z, Gd, firth = FALSE)$p; p_f <- joint_refit(rd, Z, Gd, firth = TRUE)$p
        }
        jnt[[length(jnt) + 1]] <- data.frame(df = jr$df, p_score = jr$p_score, p_reported = jr$p, method = jr$method, p_ml = p_ml, p_firth = p_f,
                                             p_acat = jr$p_acat, min_ev = min(sapply(r$marginal, function(m) if (is.na(m$beta)) Inf else m$ev)))
        if (length(allrf) < n_all && jr$df >= 2) {                     # unscreened refits: the refit's own calibration
            tst <- names(which(!is.na(sapply(r$marginal, `[[`, "beta"))))
            Z <- cbind(LA_AFR = hv$AFR, LA_AMR = hv$AMR); Gd <- do.call(cbind, dv[tst])
            allrf[[length(allrf) + 1]] <- c(p_score = jr$p_score, p_ml = joint_refit(rd, Z, Gd, firth = FALSE)$p, p_firth = joint_refit(rd, Z, Gd, firth = TRUE)$p)
        }
    }
    done <- done + B
}
one <- as.data.frame(do.call(rbind, one)); one$test <- c("TOTAL", anc)[one$test]
saveRDS(list(trait = trait, n = n, rate = er, maf = m0, events = sum(event), seed = seed, one = one, joint = do.call(rbind, jnt),
             allrefit = if (length(allrf)) as.data.frame(do.call(rbind, allrf)) else NULL,
             secs = as.numeric(difftime(Sys.time(), t0, units = "secs"))), out)
cat(sprintf("%s n=%d rate=%.2f (events %d) maf=%.3f variants=%d 1-df tests=%d in %.0fs\n", trait, n, er, sum(event), m0, nv, nrow(one),
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))
