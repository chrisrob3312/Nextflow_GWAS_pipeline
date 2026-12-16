# simstudy/tests/fixture.R: a TOY dataset that meets the contract (INTERFACES.md section 1), written with the lib's own
# writers. It is NOT the simulator (simstudy/sim/): no admixture model worth the name, no planted calibration problem.
# It exists so that the engine, comparator, meta, chain and report builders can code and test against a valid dataset
# folder before the simulator is finished, and so that the contract test has something to check.
#   ss_make_fixture(dir, n = 60, K = 3, m_bg = 20, m_null = 15, n_causal = 5, reps = 2, seed = 1, dosage_noise = 0,
#                   la_error = 0.05, cell_id = "c00001", block = 1)
ss_make_fixture <- function(dir, n = 60L, K = 3L, m_bg = 20L, m_null = 15L, n_causal = 5L, reps = 2L, seed = 1L,
                            dosage_noise = 0, la_error = 0.05, cell_id = "c00001", block = 1L) {
    set.seed(seed)
    m <- m_bg + m_null + n_causal; anc <- paste0("anc", seq_len(K))
    # people: 10 sib pairs first, then singletons; a third single-background people, the rest admixed
    npair <- min(10L, n %/% 4L); fam <- c(rep(seq_len(npair), each = 2L), npair + seq_len(n - 2L * npair))
    Q <- matrix(rgamma(n * K, 2), n, K); Q <- Q / rowSums(Q)
    single <- seq_len(n) > 2L * npair & seq_len(n) %% 3L == 0L
    Q[single, ] <- 0; Q[cbind(which(single), sample.int(K, sum(single), TRUE))] <- 1
    Q[seq(2L, 2L * npair, 2L), ] <- Q[seq(1L, 2L * npair, 2L), ]                 # sibs share their global ancestry
    group <- ifelse(apply(Q, 1, max) == 1, paste0("G", max.col(Q)), "MIX")
    samples <- data.table(iid = sprintf("s%04d", seq_len(n)), fid = sprintf("f%04d", fam), pid = "0", mid = "0", sex = sample(1:2, n, TRUE),
                          group = group, in_family = as.integer(seq_len(n) <= 2L * npair), fam_type = ifelse(seq_len(n) <= 2L * npair, "sibpair", "single"))
    # variants: the three sets interleaved over chromosomes, sorted by chr, pos
    set <- sample(rep(SS_SET, c(m_bg, m_null, n_causal)))
    chr <- sort(sample(1:22, m, TRUE)); pos <- ave(seq_len(m), chr, FUN = function(i) 1000L * seq_along(i))
    AF <- matrix(pmin(0.9, pmax(0.05, rep(runif(m, 0.1, 0.5), K) + rnorm(m * K, 0, 0.08))), m, K)
    # haplotypes: background from Q, allele from the background's frequency; sib 2 copies sib 1's haplotype 1 (they share exactly one allele by descent everywhere: ibd1 = 1)
    draw_anc <- function() { cum <- t(apply(Q, 1, cumsum)); u <- matrix(runif(n * m), n, m); matrix(1L + rowSums(array(u, c(n, m, K - 1L)) > aperm(array(cum[, -K, drop = FALSE], c(n, K - 1L, m)), c(1, 3, 2)), dims = 2L), n, m) }
    an1 <- draw_anc(); an2 <- draw_anc()
    al <- function(an) matrix(rbinom(n * m, 1L, AF[cbind(rep(seq_len(m), each = n), as.vector(an))]), n, m)
    al1 <- al(an1); al2 <- al(an2)
    s1 <- seq(1L, 2L * npair, 2L); s2 <- s1 + 1L; al1[s2, ] <- al1[s1, ]; an1[s2, ] <- an1[s1, ]
    # observed calls: local-ancestry error; dosage noise
    flip <- matrix(runif(n * m) < la_error, n, m); on1 <- an1; on1[flip] <- (an1[flip] %% K) + 1L
    flip <- matrix(runif(n * m) < la_error, n, m); on2 <- an2; on2[flip] <- (an2[flip] %% K) + 1L
    h <- ss_hap_open(file.path(dir, "hap_true.bin")); ss_hap_append(h, al1, al2, an1, an2); ss_hap_close(h)
    if (dosage_noise > 0) {
        nz <- function(a) pmin(1, pmax(0, a + rnorm(length(a), 0, sqrt(dosage_noise) / 2)))
        d1 <- matrix(nz(al1), n, m); d2 <- matrix(nz(al2), n, m)
        h <- ss_hap_open(file.path(dir, "hapdose_obs.bin")); ss_hapdose_append(h, d1, d2); ss_hap_close(h)
        ol1 <- (d1 >= 0.5) + 0L; ol2 <- (d2 >= 0.5) + 0L
    } else { ol1 <- al1; ol2 <- al2 }
    h <- ss_hap_open(file.path(dir, "hap_obs.bin")); ss_hap_append(h, ol1, ol2, on1, on2); ss_hap_close(h)
    qhat <- sapply(seq_len(K), function(k) rowMeans((on1 == k) + (on2 == k)) / 2)
    for (k in seq_len(K)) set(samples, j = paste0("q_", k), value = Q[, k])
    for (k in seq_len(K)) set(samples, j = paste0("qhat_", k), value = qhat[, k])
    samples[, `:=`(x1 = rnorm(n), x2 = rbinom(n, 1L, 0.4))]
    variants <- data.table(variant_id = sprintf("v%06d", seq_len(m)), chr = chr, pos = pos, set = set)
    for (k in seq_len(K)) set(variants, j = paste0("af_", k), value = round(AF[, k], 5))
    variants[, af_obs := round(colMeans(ol1 + ol2) / 2, 5)]
    causal <- which(set == "causal")
    truth <- CJ(trait = names(SS_TRAITS), variant_id = variants$variant_id[causal], k = seq_len(K), sorted = FALSE)
    truth[, `:=`(beta = c(quant = 0.5, mrd = 0.5, binary = 0.6, tte = 0.5)[trait], pattern = "shared")]
    kin <- rbind(data.table(i = seq_len(n), j = seq_len(n), kinship = 0.5, ibd1 = 0, ibd2 = 1), data.table(i = s1, j = s2, kinship = 0.25, ibd1 = 1, ibd2 = 0))[order(i, j)]
    G <- al1 + al2; lp <- as.numeric(scale(G[, causal, drop = FALSE] %*% rep(0.5, length(causal)))) * 0.5 + 0.5 * Q[, K] + 0.2 * samples$x1
    pheno <- data.table(iid = samples$iid)
    for (r in seq_len(reps)) {
        tag <- sprintf("r%03d", r); y <- lp + rnorm(n)
        set(pheno, j = paste0("quant__", tag), value = round(y, 5))
        z <- lp + rnorm(n); set(pheno, j = paste0("mrd__", tag), value = round(pmax(0, z - quantile(z, 0.75)), 5))
        set(pheno, j = paste0("binary__", tag), value = as.integer(lp + rlogis(n) > quantile(lp, 0.7)))
        te <- rexp(n, 0.1 * exp(lp)); ce <- runif(n, 0, quantile(te, 0.8))
        set(pheno, j = paste0("tte_time__", tag), value = round(pmax(pmin(te, ce), 1e-4), 5)); set(pheno, j = paste0("tte_event__", tag), value = as.integer(te <= ce))
    }
    meta <- list(cell_id = cell_id, block = block, seed = seed, n = n, m = m, K = K, anc_labels = paste(anc, collapse = ","),
                 groups = paste(sort(unique(group)), collapse = ","), reps = reps, traits = paste(names(SS_TRAITS), collapse = ","),
                 covariates = "x1,x2,sex", dosage_noise = dosage_noise, la_error = la_error, generator = "simstudy/tests/fixture.R (toy)")
    ss_write_dataset_tables(dir, meta, samples, variants, truth, kin, pheno)
    ss_finish_dataset(dir)
    invisible(dir)
}
# A toy method with the registry signature: the total-dose linear / logistic / Cox score-free Wald test by plain
# regression, one variant at a time. For tests only (it loops over variants; real methods must not).
ss_toy_method <- function(ds, trait, mode, args) {
    idx <- c(ds$idx$null, ds$idx$causal); h <- ss_read_hap(ds, idx); G <- ss_dose(h); X <- ss_covariates(ds); ph <- ss_pheno(ds, trait, args$rep)
    if (isTRUE(args$fail)) stop("planted failure")
    if (isTRUE(args$missing_tool)) return(ss_status("not_installed", "no such tool"))
    out <- lapply(seq_along(idx), function(j) {
        g <- G[, j]; if (var(g) == 0) return(c(NA, NA))
        if (ph$type == "tte") { if (!requireNamespace("survival", quietly = TRUE)) return(c(NA, NA)); co <- summary(survival::coxph(survival::Surv(ph$time, ph$event) ~ g + X))$coefficients; co["g", c("coef", "se(coef)")] }
        else { fam <- if (ph$type == "binary") binomial() else gaussian(); co <- summary(glm(ph$y ~ g + X, family = fam))$coefficients; co["g", 1:2] }
    })
    b <- vapply(out, `[`, 0, 1); se <- vapply(out, `[`, 0, 2)
    ss_result(variant_id = ds$variants$variant_id[idx], test = "total", p = 2 * pnorm(-abs(b / se)), df = 1, beta = b, se = se, stat = b / se,
              n = ds$n, mac = colSums(G), status = ifelse(is.na(b), "not_applicable", "ok"), rule_spa = 0L, rule_other = "toy=1")
}
