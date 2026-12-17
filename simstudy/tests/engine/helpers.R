# simstudy/tests/engine/helpers.R: inline simulated datasets for the engine's own tests (simulated data only).
# eng_test_dataset() writes a dataset folder that meets the contract with the lib's writers, like tests/fixture.R but
# with the knobs the engine tests need: allele-frequency range, frequency differences between backgrounds, sib pairs
# with a shared family effect, prevalence, censoring, a one-ancestry option, and NO effect at the 'null' variants.
eng_test_dataset <- function(dir, n = 400L, K = 3L, m = 200L, maf = c(0.05, 0.5), fst = 0.1, npair = 0L, fam_sd = 0, anc_effect = 0.5, prevalence = 0.3,
                             event_rate = 0.5, one_ancestry = FALSE, seed = 1L, reps = 1L, n_causal = 2L, group_sd = NULL, entry_share = 0) {
    set.seed(seed); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    anc <- paste0("anc", seq_len(K))
    fam <- c(rep(seq_len(npair), each = 2L), npair + seq_len(n - 2L * npair))
    Q <- matrix(rgamma(n * K, 1.5), n, K); Q <- Q / rowSums(Q)
    single <- seq_len(n) > 2L * npair & seq_len(n) %% 3L == 0L
    Q[single, ] <- 0; Q[cbind(which(single), sample.int(K, sum(single), TRUE))] <- 1
    if (one_ancestry) { Q[] <- 0; Q[, 1] <- 1 }
    if (npair > 0) Q[seq(2L, 2L * npair, 2L), ] <- Q[seq(1L, 2L * npair, 2L), ]
    group <- ifelse(apply(Q, 1, max) == 1, paste0("G", max.col(Q)), "MIX")
    samples <- data.table(iid = sprintf("s%05d", seq_len(n)), fid = sprintf("f%05d", fam), pid = "0", mid = "0", sex = sample(1:2, n, TRUE), group = group,
                          in_family = as.integer(seq_len(n) <= 2L * npair), fam_type = ifelse(seq_len(n) <= 2L * npair, "sibpair", "single"))
    set <- c(rep("null", m - n_causal), rep("causal", n_causal)); chr <- sort(sample(1:22, m, TRUE)); pos <- ave(seq_len(m), chr, FUN = function(i) 1000L * seq_along(i))
    f0 <- runif(m, maf[1], maf[2])
    AF <- if (fst > 0) matrix(rbeta(m * K, rep(f0, K) * (1 - fst) / fst, rep(1 - f0, K) * (1 - fst) / fst), m, K) else matrix(f0, m, K)
    cum <- t(apply(Q, 1, cumsum))
    draw_anc <- function() { u <- matrix(runif(n * m), n, m); a <- matrix(1L, n, m); for (k in seq_len(K - 1L)) a <- a + (u > cum[, k]); a }
    an1 <- draw_anc(); an2 <- draw_anc()
    al <- function(an) matrix(rbinom(n * m, 1L, AF[cbind(rep(seq_len(m), each = n), as.vector(an))]), n, m)
    al1 <- al(an1); al2 <- al(an2)
    s1 <- seq_len(npair) * 2L - 1L; s2 <- s1 + 1L
    if (npair > 0) { al1[s2, ] <- al1[s1, ]; an1[s2, ] <- an1[s1, ] }            # sibs share haplotype 1 everywhere (ibd1 = 1)
    for (f in c("hap_true.bin", "hap_obs.bin")) { h <- ss_hap_open(file.path(dir, f)); ss_hap_append(h, al1, al2, an1, an2); ss_hap_close(h) }
    qhat <- sapply(seq_len(K), function(k) rowMeans((an1 == k) + (an2 == k)) / 2)
    for (k in seq_len(K)) set(samples, j = paste0("q_", k), value = Q[, k])
    for (k in seq_len(K)) set(samples, j = paste0("qhat_", k), value = qhat[, k])
    samples[, x1 := rnorm(n)]
    variants <- data.table(variant_id = sprintf("v%06d", seq_len(m)), chr = chr, pos = pos, set = set)
    for (k in seq_len(K)) set(variants, j = paste0("af_", k), value = round(AF[, k], 5))
    variants[, af_obs := round(colMeans(al1 + al2) / 2, 5)]
    causal <- which(set == "causal")
    truth <- CJ(trait = names(SS_TRAITS), variant_id = variants$variant_id[causal], k = seq_len(K), sorted = FALSE)
    truth[, `:=`(beta = 0.3, pattern = "shared")]
    kin <- data.table(i = seq_len(n), j = seq_len(n), kinship = 0.5, ibd1 = 0, ibd2 = 1)
    if (npair > 0) kin <- rbind(kin, data.table(i = s1, j = s2, kinship = 0.25, ibd1 = 1, ibd2 = 0))[order(i, j)]
    G <- al1 + al2
    pheno <- data.table(iid = samples$iid)
    for (r in seq_len(reps)) {
        tag <- sprintf("r%03d", r)
        fe <- rnorm(max(fam), 0, fam_sd)[fam]
        lp <- as.numeric(G[, causal, drop = FALSE] %*% rep(0.3, length(causal))) + anc_effect * Q[, K] + 0.2 * samples$x1 + fe
        sdv <- if (is.null(group_sd)) 1 else group_sd[match(group, sort(unique(group)))]
        y <- lp + rnorm(n) * sdv
        set(pheno, j = paste0("quant__", tag), value = round(y, 5))
        z <- lp + rnorm(n); set(pheno, j = paste0("mrd__", tag), value = round(pmax(0, z - quantile(z, 0.75)), 5))
        set(pheno, j = paste0("binary__", tag), value = as.integer(lp + rlogis(n) > quantile(lp + rlogis(n), 1 - prevalence)))
        te <- rexp(n, 0.1 * exp(lp)); ce <- runif(n, 0, quantile(te, min(0.999, event_rate * 1.6)))
        set(pheno, j = paste0("tte_time__", tag), value = round(pmax(pmin(te, ce), 1e-4), 5)); set(pheno, j = paste0("tte_event__", tag), value = as.integer(te <= ce))
        if (entry_share > 0) { tt <- pheno[[paste0("tte_time__", tag)]]                    # delayed entry at another person's time (exact ties)
            set(pheno, j = paste0("tte_entry__", tag), value = vapply(seq_len(n), function(i) { c <- tt[tt < tt[i]]; if (runif(1) < entry_share && length(c)) c[sample.int(length(c), 1)] else 0 }, 0)) }
    }
    meta <- list(cell_id = "c00001", block = 1L, seed = seed, n = n, m = m, K = K, anc_labels = paste(anc, collapse = ","), groups = paste(sort(unique(group)), collapse = ","),
                 reps = reps, traits = paste(names(SS_TRAITS), collapse = ","), covariates = "x1", dosage_noise = 0, la_error = 0, generator = "simstudy/tests/engine/helpers.R (test data)")
    ss_write_dataset_tables(dir, meta, samples, variants, truth, kin, pheno); ss_finish_dataset(dir)
    ss_open_dataset(dir)
}
