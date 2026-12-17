# ============================================================================
# simstudy/sim/sim_lib.R: the simulator of one dataset (one cell x one replicate block), INTERFACES.md sections 1-2
# ============================================================================
# Functions only (simulate_block.R is the command line). Everything is an argument; nothing reads the environment.
#   ss_simulate_block(cell, block, out_dir, ...)   one grid row + a block number -> a dataset folder with _DONE
# built from
#   ss_sim_templates()      pedigree templates, with their expected kinship / IBD1 / IBD2
#   ss_sim_people()         families + singletons, global ancestry (Dirichlet), ancestry groups of mode A
#   ss_sim_variants()       chromosome layout and per-background allele frequencies (Balding-Nichols + local gap)
#   ss_sim_genotypes()      tract-based local ancestry, alleles, gene dropping with recombination, observation error;
#                           writes the haplotype files in chunks of variants (memory-bounded)
#   ss_sim_effects()        per-background causal effects of every trait
#   ss_sim_phenotypes()     quant, mrd, binary, time to event for every replicate
#   ss_sim_estimate_kinship()  optional: kinship estimated from the simulated genotypes (ancestry-adjusted)
# The model is written out in simstudy/sim/README.md. No per-variant loop: a chunk of variants is one set of
# whole-matrix operations; the only loops are over chunks, pedigree depth (<= 2), traits and replicates.
# ============================================================================

SS_SIM_GENERATOR <- "simstudy/sim/sim_lib.R v1"
SS_SIM_CHR <- list(bg = 1:6, null = 7:12, causal = 13:22)      # the three variant sets never share a chromosome

# --- pedigrees ---------------------------------------------------------------------------------------------------------
# A template lists its members in an order where parents come before children: fa / mo = member number or 0 (founder),
# sampled = is the member in the dataset, sex = 1 / 2 / 0 (drawn). Unsampled members are simulated and then dropped,
# which is how second- and third-degree pairs arise without their connecting relatives.
.ss_tpl <- function(fa, mo, sampled, sex, degree) {
    k <- length(fa); phi <- matrix(0, k, k)
    for (i in seq_len(k)) {                                   # kinship by the usual recursion (tiny: k <= 10)
        if (fa[i] > 0) { for (j in seq_len(i - 1L)) phi[i, j] <- phi[j, i] <- 0.5 * (phi[fa[i], j] + phi[mo[i], j]); phi[i, i] <- 0.5 * (1 + phi[fa[i], mo[i]]) }
        else phi[i, i] <- 0.5
    }
    ibd2 <- matrix(0, k, k)                                   # both alleles shared: paternal with paternal and maternal with maternal, or crossed
    nf <- which(fa > 0)
    for (i in nf) for (j in nf) if (i != j) ibd2[i, j] <- phi[fa[i], fa[j]] * phi[mo[i], mo[j]] + phi[fa[i], mo[j]] * phi[mo[i], fa[j]]
    diag(ibd2) <- 1
    ibd1 <- 4 * phi - 2 * ibd2; diag(ibd1) <- 0
    if (any(abs(diag(phi) - 0.5) > 1e-12)) stop("template with inbreeding: the IBD formula does not hold")
    level <- integer(k); for (i in seq_len(k)) if (fa[i] > 0) level[i] <- 1L + max(level[fa[i]], level[mo[i]])
    list(fa = as.integer(fa), mo = as.integer(mo), sampled = as.logical(sampled), sex = as.integer(sex), size = k, n_sampled = sum(sampled),
         level = level, phi = phi, ibd1 = ibd1, ibd2 = ibd2, degree = degree)
}
ss_sim_templates <- function() list(
    sibpair        = .ss_tpl(c(0, 0, 1, 1), c(0, 0, 2, 2), c(FALSE, FALSE, TRUE, TRUE), c(1, 2, 0, 0), 1L),
    parent_child_f = .ss_tpl(c(0, 0, 1), c(0, 0, 2), c(TRUE, FALSE, TRUE), c(1, 2, 0), 1L),
    parent_child_m = .ss_tpl(c(0, 0, 1), c(0, 0, 2), c(FALSE, TRUE, TRUE), c(1, 2, 0), 1L),
    trio           = .ss_tpl(c(0, 0, 1), c(0, 0, 2), c(TRUE, TRUE, TRUE), c(1, 2, 0), 1L),
    nuclear4       = .ss_tpl(c(0, 0, 1, 1), c(0, 0, 2, 2), rep(TRUE, 4), c(1, 2, 0, 0), 1L),
    # grandparents 1, 2; their children 3 (son), 4 (daughter); spouses 5 (wife of 3), 6 (husband of 4); grandchildren 7-10
    threegen       = .ss_tpl(c(0, 0, 1, 1, 0, 0, 3, 3, 6, 6), c(0, 0, 2, 2, 0, 0, 5, 5, 4, 4), rep(TRUE, 10), c(1, 2, 1, 2, 2, 1, 0, 0, 0, 0), 1L),
    halfsib        = .ss_tpl(c(0, 0, 0, 1, 1), c(0, 0, 0, 2, 3), c(FALSE, FALSE, FALSE, TRUE, TRUE), c(1, 2, 2, 0, 0), 2L),
    grandparent    = .ss_tpl(c(0, 0, 1, 0, 3), c(0, 0, 2, 0, 4), c(TRUE, FALSE, FALSE, FALSE, TRUE), c(1, 2, 1, 2, 0), 2L),
    avuncular      = .ss_tpl(c(0, 0, 1, 1, 0, 4), c(0, 0, 2, 2, 0, 5), c(FALSE, FALSE, TRUE, FALSE, FALSE, TRUE), c(1, 2, 0, 1, 2, 0), 2L),
    cousins        = .ss_tpl(c(0, 0, 1, 1, 0, 0, 3, 6), c(0, 0, 2, 2, 0, 0, 5, 4), c(rep(FALSE, 6), TRUE, TRUE), c(1, 2, 1, 2, 2, 1, 0, 0), 3L))
# which templates a cell uses, with their probabilities (per family). rel_degree 2 / 3 replace the structure: the
# closest pair in a family is then second- / third-degree, which no first-degree structure can give.
ss_sim_family_mix <- function(fam_structure, rel_degree = 1L) {
    if (rel_degree == 2L) return(c(halfsib = 1, grandparent = 1, avuncular = 1) / 3)
    if (rel_degree == 3L) return(c(cousins = 1))
    if (rel_degree != 1L) ss_stop("rel_degree must be 1, 2 or 3")
    switch(fam_structure, sibpair = c(sibpair = 1), parent_child = c(parent_child_f = 0.5, parent_child_m = 0.5), trio = c(trio = 1),
           nuclear4 = c(nuclear4 = 1), threegen = c(threegen = 1),
           mixed = c(sibpair = 0.3, parent_child_f = 0.1, parent_child_m = 0.1, trio = 0.2, nuclear4 = 0.2, threegen = 0.1),
           ss_stop("unknown fam_structure '", fam_structure, "'"))
}

.ss_rdirichlet <- function(n, alpha) {                       # alpha: n x K matrix of shapes
    g <- matrix(rgamma(length(alpha), shape = alpha), nrow(alpha)); s <- rowSums(g)
    bad <- !(s > 0); if (any(bad)) { g[bad, ] <- 0; g[cbind(which(bad), max.col(alpha[bad, , drop = FALSE]))] <- 1; s[bad] <- 1 }
    g / s
}

# ss_sim_people(): everyone who is simulated (dataset members and the unsampled connecting relatives).
#   n               people in the dataset
#   q_mean          K mean global-ancestry proportions (background K is the focal / minority background)
#   admix_spread    Dirichlet concentration of an admixed founder (alpha = admix_spread * mean)
#   frac_admixed    share of admixed founders; the others carry one background only (they are mode A's groups G1..GK)
#   fam_share       share of the n people who belong to a family; fam_structure, rel_degree: see ss_sim_family_mix()
#   fam_minority_enrich  share of the focal background's ancestry mass that sits in families (0, or anything not above
#                   the family share = no enrichment)
# Founders of one family are all admixed (independent Dirichlet draws) or all of one background (couples do not cross
# groups), so a family stays in one ancestry group. A child's global ancestry is the mean of its parents'.
# Value: list(people = data.table(id, fam, member, fa, mo, level, sex, sampled, fam_type), Q (nsim x K), sample_id (the
# n simulated ids in dataset order), kinship (the contract's table over dataset rows), mix (templates used),
# q_mean_family / q_mean_single (the means after enrichment)).
ss_sim_people <- function(n, q_mean, admix_spread = 10, frac_admixed = 0.6, fam_share = 0.15, fam_structure = "mixed", rel_degree = 1L,
                          fam_minority_enrich = 0) {
    K <- length(q_mean); n <- as.integer(n)
    if (K < 2 || abs(sum(q_mean) - 1) > 1e-6 || any(q_mean < 0)) ss_stop("q_mean must be K >= 2 proportions that sum to 1")
    if (admix_spread <= 0) ss_stop("admix_spread must be > 0")
    tpl <- ss_sim_templates(); mix <- ss_sim_family_mix(fam_structure, as.integer(rel_degree))
    ns <- vapply(tpl[names(mix)], function(t) t$n_sampled, 1L)
    target <- as.integer(round(fam_share * n)); ftype <- character(0)
    if (target >= min(ns)) {
        ty <- sample(names(mix), ceiling(target / min(ns)), replace = TRUE, prob = mix)
        ftype <- ty[cumsum(ns[ty]) <= target]
    }
    ftype <- ftype[order(match(ftype, names(tpl)))]                       # families of one template are contiguous
    n_fam_people <- sum(ns[ftype]); n_single <- n - n_fam_people
    fs <- n_fam_people / n
    # ancestry means of family founders and of singletons (enrichment of the focal background in families)
    muF <- muS <- q_mean
    if (fam_minority_enrich > fs && fs > 0 && fs < 1 && q_mean[K] > 0) {
        mF <- min(0.9, fam_minority_enrich * q_mean[K] / fs); mS <- (q_mean[K] - fs * mF) / (1 - fs)
        if (mS < 0) ss_stop("fam_minority_enrich = ", fam_minority_enrich, " cannot be met with fam_share ", fam_share)
        resc <- function(m) c(q_mean[-K] / sum(q_mean[-K]) * (1 - m), m)
        muF <- resc(mF); muS <- resc(mS)
    }
    draw_units <- function(nu, mu) {                                    # one row per unit: admixed? else which background
        list(adm = runif(nu) < frac_admixed, bg = sample.int(K, nu, replace = TRUE, prob = mu))
    }
    parts <- list(); Qs <- list(); kin <- list(); off <- 0L; samp_off <- 0L; fam_no <- 0L
    for (ty in unique(ftype)) {
        t <- tpl[[ty]]; nf <- sum(ftype == ty); k <- t$size
        base <- off + (rep(seq_len(nf), each = k) - 1L) * k; mem <- rep(seq_len(k), nf)
        sex <- rep(t$sex, nf); z <- sex == 0L; sex[z] <- sample(1:2, sum(z), replace = TRUE)
        parts[[ty]] <- data.table(id = base + mem, fam = fam_no + rep(seq_len(nf), each = k), member = mem,
                                  fa = ifelse(rep(t$fa, nf) > 0L, base + rep(t$fa, nf), 0L), mo = ifelse(rep(t$mo, nf) > 0L, base + rep(t$mo, nf), 0L),
                                  level = rep(t$level, nf), sex = sex, sampled = rep(t$sampled, nf), fam_type = ty)
        u <- draw_units(nf, muF)
        Q <- matrix(0, nf * k, K); isf <- rep(t$fa == 0L, nf); famrow <- rep(seq_len(nf), each = k)
        fa_adm <- isf & u$adm[famrow]; fa_one <- isf & !u$adm[famrow]
        if (any(fa_adm)) Q[fa_adm, ] <- .ss_rdirichlet(sum(fa_adm), matrix(admix_spread * muF, sum(fa_adm), K, byrow = TRUE))
        if (any(fa_one)) Q[cbind(which(fa_one), u$bg[famrow[fa_one]])] <- 1
        for (lv in seq_len(max(t$level))) { ch <- which(rep(t$level, nf) == lv); b <- (famrow[ch] - 1L) * k
            Q[ch, ] <- (Q[b + rep(t$fa, nf)[ch], , drop = FALSE] + Q[b + rep(t$mo, nf)[ch], , drop = FALSE]) / 2 }
        Qs[[ty]] <- Q
        # expected kinship of the sampled pairs, as dataset row numbers
        sm <- which(t$sampled); pr <- which(upper.tri(t$phi[sm, sm, drop = FALSE]) & t$phi[sm, sm, drop = FALSE] > 0, arr.ind = TRUE)
        if (nrow(pr)) { fo <- samp_off + (seq_len(nf) - 1L) * t$n_sampled
            kin[[ty]] <- data.table(i = rep(fo, each = nrow(pr)) + pr[, 1], j = rep(fo, each = nrow(pr)) + pr[, 2],
                                    kinship = rep(t$phi[sm, sm][pr], nf), ibd1 = rep(t$ibd1[sm, sm][pr], nf), ibd2 = rep(t$ibd2[sm, sm][pr], nf)) }
        off <- off + nf * k; samp_off <- samp_off + nf * t$n_sampled; fam_no <- fam_no + nf
    }
    if (n_single > 0) {
        u <- draw_units(n_single, muS); Q <- matrix(0, n_single, K)
        if (any(u$adm)) Q[u$adm, ] <- .ss_rdirichlet(sum(u$adm), matrix(admix_spread * muS, sum(u$adm), K, byrow = TRUE))
        if (any(!u$adm)) Q[cbind(which(!u$adm), u$bg[!u$adm])] <- 1
        parts[["single"]] <- data.table(id = off + seq_len(n_single), fam = fam_no + seq_len(n_single), member = 1L, fa = 0L, mo = 0L, level = 0L,
                                        sex = sample(1:2, n_single, replace = TRUE), sampled = TRUE, fam_type = "single")
        Qs[["single"]] <- Q
    }
    people <- rbindlist(parts); Q <- do.call(rbind, Qs); Q <- Q / rowSums(Q)
    sample_id <- people$id[people$sampled]
    if (length(sample_id) != n) ss_stop("internal: ", length(sample_id), " sampled people, expected ", n)
    kinship <- rbind(data.table(i = seq_len(n), j = seq_len(n), kinship = 0.5, ibd1 = 0, ibd2 = 1), rbindlist(kin))
    setorder(kinship, i, j)
    list(people = people, Q = Q, sample_id = sample_id, kinship = kinship, mix = mix, n_families = length(ftype), n_family_people = n_fam_people,
         q_mean_family = muF, q_mean_single = muS)
}

# --- variants ----------------------------------------------------------------------------------------------------------
# ss_sim_variants(): the variant table with its genetic map and the true ALT frequency on every background.
#   Layout: background variants on chromosomes 1-6, null variants on 7-12, causal variants on 13-22, each chromosome
#   chr_morgans long, 1 cM per Mb. A null variant therefore shares no chromosome with anything that has an effect: it
#   is null for every trait, also through admixture linkage and through relatives. Causal variants are evenly spaced.
#   Frequencies (Balding-Nichols): ancestral p0, then per background Beta(p0 (1-F)/F, (1-p0) (1-F)/F), F = fst.
#     bg:      p0 ~ U(bg_maf_range), always with fst
#     tested (null, causal): p0 = maf. maf_pattern "similar": p0 on every background. "differ": Balding-Nichols with
#              fst, then the focal background K gets + af_gap_local (the explicit local gap).
#   Frequencies are kept inside [af_min, 1 - af_min].
ss_sim_variants <- function(m_bg, m_null, n_causal, K, fst = 0.05, af_gap_local = 0.05, maf = 0.05, maf_pattern = "differ",
                            chr_morgans = 1.5, af_min = 1e-4, bg_maf_range = c(0.05, 0.5)) {
    if (!maf_pattern %in% c("similar", "differ")) ss_stop("maf_pattern must be similar or differ")
    if (m_null < 1) ss_stop("m_null must be >= 1")
    lay <- function(set, cnt, even) {
        if (cnt == 0) return(NULL)
        chrs <- SS_SIM_CHR[[set]]; chr <- sort(rep_len(chrs, cnt)); per <- tabulate(match(chr, chrs), length(chrs))
        M <- if (even) unlist(lapply(per, function(c) (seq_len(c) - 0.5) / c * chr_morgans)) else unlist(lapply(per, function(c) sort(runif(c, 0, chr_morgans))))
        data.table(chr = chr, M = M, set = set)
    }
    v <- rbind(lay("bg", m_bg, FALSE), lay("null", m_null, FALSE), lay("causal", n_causal, TRUE))
    m <- nrow(v)
    v[, pos := 1L + as.integer(floor(M * 1e8))]
    v[, pos := pos + cumsum(c(0L, diff(pos) == 0L)), by = chr]                       # strictly increasing within a chromosome
    first <- !duplicated(v$chr); v[, dM := c(0, diff(M))]; v$dM[first] <- Inf; v[, newchr := first]
    bn <- function(p0) {
        if (fst <= 0) return(matrix(p0, length(p0), K))
        matrix(rbeta(length(p0) * K, rep(p0 * (1 - fst) / fst, K), rep((1 - p0) * (1 - fst) / fst, K)), length(p0), K)
    }
    AF <- matrix(NA_real_, m, K); isbg <- v$set == "bg"
    if (any(isbg)) AF[isbg, ] <- bn(runif(sum(isbg), bg_maf_range[1], bg_maf_range[2]))
    nt <- sum(!isbg)
    if (maf_pattern == "similar") AF[!isbg, ] <- maf
    else { A <- bn(rep(maf, nt)); A[, K] <- A[, K] + af_gap_local; AF[!isbg, ] <- A }
    AF[] <- pmin(pmax(AF, af_min), 1 - af_min)
    v[, variant_id := sprintf("v%06d", seq_len(m))]
    list(variants = v[, .(variant_id, chr, pos, set)], AF = AF, dM = v$dM, newchr = v$newchr, M = v$M)
}

# --- genotypes ---------------------------------------------------------------------------------------------------------
# ss_sim_genotypes(): draws and writes the haplotypes, chunk of variants by chunk of variants.
#   Founder haplotypes: local ancestry is a renewal process along the chromosome: between two variants d Morgans apart
#     the tract ends with probability 1 - exp(-gen_admix * d) and a new background is drawn from the person's global
#     proportions (so the tract-length scale is 1 / gen_admix Morgans and the genome-wide share is q). The allele is
#     Bernoulli(af of that background).
#   Children (gene dropping): haplotype 1 is a recombinant of the father's two haplotypes, haplotype 2 of the
#     mother's; crossover between adjacent variants with probability (1 - exp(-2 d)) / 2 (Haldane), a fair coin at each
#     chromosome start. The byte (allele + background) is copied, so local ancestry is inherited with the allele.
#   Observation: la_error = share of haplotype-sites whose called background is replaced by another one (uniform over
#     the K - 1 others, independent over sites); dosage_noise = 1 - r2: the haplotype dosage is Beta with mean
#     p + r2 (a - p) and concentration 1 / r2 (p = the background's frequency, a = the true allele), which gives
#     squared correlation r2 with the truth and E[a | dosage] = dosage, inside [0, 1]; stored in steps of 1 / 250;
#     hard call = stored dosage >= 0.5.
#   chunk_variants: variants drawn and written at a time. Memory is about 150 bytes x people x chunk_variants, whatever
#     the number of variants. It is a fixed number, not derived from the memory at hand, because the random draws are
#     laid out per chunk: the same chunk_variants gives the same bytes on every machine.
#   W (m_bg x P, or NULL): weights of the polygenic scores; the score uses the true allele minus the frequency of its
#     background, so it carries no ancestry mean and follows identity by descent only.
# Value: list(qhat (n x K), af_obs (m), prs (n x P or NULL), cd (n x n_causal x K true ALT dose per background),
#   bg_dose (n x m_bg raw, observed hard-call dose; only keep_bg_dose), bg_alt / bg_cnt (m_bg x K observed ALT count and
#   haplotype count per called background; only keep_bg_dose), la_error_realised, dosage_r2_realised).
ss_sim_genotypes <- function(pp, vv, dir, gen_admix = 10, la_error = 0, dosage_noise = 0, W = NULL, chunk_variants = 256L, keep_bg_dose = FALSE) {
    people <- pp$people; Q <- pp$Q; K <- ncol(Q); nsim <- nrow(people); sid <- pp$sample_id; n <- length(sid)
    m <- nrow(vv$variants); set <- vv$variants$set; AF <- vv$AF
    if (gen_admix <= 0) ss_stop("gen_admix must be > 0")
    fo <- which(people$level == 0L); nfh <- 2L * length(fo); fcols <- as.vector(rbind(2L * fo - 1L, 2L * fo))
    cumQ <- t(apply(Q[fo, , drop = FALSE], 1, cumsum))[, seq_len(K - 1L), drop = FALSE]
    lv <- lapply(seq_len(max(people$level)), function(l) { ch <- which(people$level == l)
        list(cols = as.vector(rbind(2L * ch - 1L, 2L * ch)), par = as.vector(rbind(people$fa[ch], people$mo[ch])), state = integer(2L * length(ch))) })
    scols <- c(2L * sid - 1L, 2L * sid); n2 <- 2L * n
    bgi <- which(set == "bg"); cai <- which(set == "causal"); bgpos <- match(seq_len(m), bgi); capos <- match(seq_len(m), cai)
    B <- as.integer(chunk_variants); if (is.na(B) || B < 1L) ss_stop("chunk_variants must be >= 1")
    state_anc <- integer(nfh); qcount <- matrix(0, n2, K); af_obs <- numeric(m)
    prs <- if (!is.null(W) && length(bgi)) matrix(0, n, ncol(W)) else NULL
    cd <- array(0L, c(n, length(cai), K))
    bg_dose <- if (keep_bg_dose) matrix(as.raw(0), n, length(bgi)) else NULL
    bg_alt <- bg_cnt <- if (keep_bg_dose) matrix(0, length(bgi), K) else NULL
    n_flip <- 0; sxy <- c(0, 0, 0, 0, 0)
    ht <- ss_hap_open(file.path(dir, "hap_true.bin")); ho <- ss_hap_open(file.path(dir, "hap_obs.bin"))
    hd <- if (dosage_noise > 0) ss_hap_open(file.path(dir, "hapdose_obs.bin")) else NULL
    ok <- FALSE
    on.exit(if (!ok) for (h in list(ht, ho, hd)) if (!is.null(h)) { try(close(h$con), silent = TRUE); unlink(h$tmp) }, add = TRUE)
    for (lo in seq(1L, m, by = B)) {
        rows <- lo:min(m, lo + B - 1L); Bc <- length(rows); AFc <- AF[rows, , drop = FALSE]; nc <- vv$newchr[rows]
        H <- matrix(0L, Bc, 2L * nsim)
        # founders: tracts by the "last renewal" trick (one cummax over the whole chunk, haplotypes side by side)
        N <- Bc * nfh; pren <- 1 - exp(-gen_admix * vv$dM[rows]); pren[nc] <- 1
        idx <- which(runif(N) < pren); first <- seq.int(1L, by = Bc, length.out = nfh)
        val <- integer(N); own <- ((idx - 1L) %/% Bc) %/% 2L + 1L
        val[idx] <- 1L + as.integer(rowSums(runif(length(idx)) > cumQ[own, , drop = FALSE]))
        lin <- integer(N); lin[idx] <- idx
        carry <- lin[first] == 0L; val[first[carry]] <- state_anc[carry]; lin[first[carry]] <- first[carry]
        anc <- val[cummax(lin)]; state_anc <- anc[first + Bc - 1L]
        H[, fcols] <- (runif(N) < AFc[rep_len(seq_len(Bc), N) + (anc - 1L) * Bc]) + 2L * (anc - 1L)
        rm(val, lin, anc, idx, own)
        # children, one pedigree depth at a time
        prec <- (1 - exp(-2 * vv$dM[rows])) / 2; prec[nc] <- 0.5
        for (l in seq_along(lv)) {
            L <- lv[[l]]; nh <- length(L$cols); if (!nh) next
            N <- Bc * nh; cs <- cumsum(runif(N) < prec)
            base <- if (nh > 1L) c(0L, cs[seq.int(Bc, by = Bc, length.out = nh - 1L)]) else 0L
            s <- (cs - rep(base, each = Bc) + rep(L$state, each = Bc)) %% 2L
            lv[[l]]$state <- s[seq.int(Bc, by = Bc, length.out = nh)]
            H[, L$cols] <- H[rep_len(seq_len(Bc), N) + (2L * rep(L$par, each = Bc) - 2L + s) * Bc]
        }
        M <- t(H[, scols, drop = FALSE]); rm(H)                       # 2n x Bc: column = n bytes of haplotype 1, then n of haplotype 2
        writeBin(as.raw(M), ht$con)
        al <- M %% 2L; an <- M %/% 2L + 1L
        need_p <- dosage_noise > 0 || (!is.null(prs) && any(set[rows] == "bg"))
        if (need_p) P <- matrix(AFc[rep(seq_len(Bc), each = n2) + (an - 1L) * Bc], n2, Bc)
        jb <- which(set[rows] == "bg")
        if (!is.null(prs) && length(jb)) { D <- (al - P)[, jb, drop = FALSE]; prs <- prs + (D[seq_len(n), , drop = FALSE] + D[n + seq_len(n), , drop = FALSE]) %*% W[bgpos[rows[jb]], , drop = FALSE] }
        jc <- which(set[rows] == "causal")
        if (length(jc)) for (k in seq_len(K)) { x <- (al[, jc, drop = FALSE] * (an[, jc, drop = FALSE] == k)); cd[, capos[rows[jc]], k] <- x[seq_len(n), , drop = FALSE] + x[n + seq_len(n), , drop = FALSE] }
        # what an analysis sees
        ano <- an
        if (la_error > 0) { fl <- which(runif(n2 * Bc) < la_error); ano[fl] <- (an[fl] - 1L + sample.int(K - 1L, length(fl), replace = TRUE)) %% K + 1L; n_flip <- n_flip + length(fl) }
        alo <- al
        if (dosage_noise > 0) {
            r2 <- 1 - dosage_noise; mu <- P + r2 * (al - P)
            d <- matrix(round(250 * rbeta(n2 * Bc, mu / r2, (1 - mu) / r2)), n2, Bc); alo <- (d >= 125) + 0L      # the hard call of the stored dosage
            writeBin(as.raw(d), hd$con); d <- d / 250
            sxy <- sxy + c(sum(d), sum(al), sum(d * d), sum(al), sum(d * al))
        }
        writeBin(if (la_error > 0 || dosage_noise > 0) as.raw(alo + 2L * (ano - 1L)) else as.raw(M), ho$con)
        af_obs[rows] <- colMeans(alo)
        qcount <- qcount + matrix(tabulate(rep_len(seq_len(n2), n2 * Bc) + (ano - 1L) * n2, nbins = n2 * K), n2, K)
        if (keep_bg_dose && length(jb)) {
            g <- alo[seq_len(n), jb, drop = FALSE] + alo[n + seq_len(n), jb, drop = FALSE]; bg_dose[, bgpos[rows[jb]]] <- as.raw(g)
            for (k in seq_len(K)) { ik <- ano[, jb, drop = FALSE] == k; bg_cnt[bgpos[rows[jb]], k] <- colSums(ik); bg_alt[bgpos[rows[jb]], k] <- colSums(ik * alo[, jb, drop = FALSE]) }
        }
    }
    ss_hap_close(ht); ss_hap_close(ho); if (!is.null(hd)) ss_hap_close(hd); ok <- TRUE
    qhat <- (qcount[seq_len(n), , drop = FALSE] + qcount[n + seq_len(n), , drop = FALSE]) / (2 * m)
    N <- as.numeric(n2) * m
    r2_real <- if (dosage_noise > 0) { cv <- sxy[5] / N - sxy[1] / N * sxy[2] / N; cv^2 / ((sxy[3] / N - (sxy[1] / N)^2) * (sxy[4] / N - (sxy[2] / N)^2)) } else 1
    list(qhat = qhat, af_obs = af_obs, prs = prs, cd = cd, bg_dose = bg_dose, bg_alt = bg_alt, bg_cnt = bg_cnt,
         la_error_realised = n_flip / N, dosage_r2_realised = r2_real, chunk_variants = B)
}

# --- effects -----------------------------------------------------------------------------------------------------------
# ss_sim_effects(): per-allele effect of every causal variant on every background, for every trait (truth.tsv).
#   pattern: shared (b everywhere), graded (0 on background 1 rising linearly to b on background K), focal (b on
#   background K only), opposite (+b on background K, -b on background 1, 0 elsewhere). ALT is the effect allele.
#   b: quant and mrd: sqrt(effect_quant / (2 maf (1 - maf))), i.e. the allele effect that explains the share
#   effect_quant of a unit-variance trait at the base frequency under a shared effect; binary: effect_binary (log odds
#   ratio); tte: effect_tte (log hazard ratio).
ss_sim_effects <- function(variant_ids, K, effect_pattern, effect_quant, effect_binary, effect_tte, maf) {
    w <- switch(effect_pattern, shared = rep(1, K), graded = (seq_len(K) - 1) / (K - 1), focal = c(rep(0, K - 1), 1), opposite = c(-1, rep(0, K - 2), 1),
                ss_stop("unknown effect_pattern '", effect_pattern, "'"))
    bq <- sqrt(effect_quant / (2 * maf * (1 - maf)))
    b <- c(quant = bq, mrd = bq, binary = effect_binary, tte = effect_tte)
    nc <- length(variant_ids)
    if (!nc) return(data.table(trait = character(0), variant_id = character(0), k = integer(0), beta = numeric(0), pattern = character(0)))
    rbindlist(lapply(names(SS_TRAITS), function(t) data.table(trait = t, variant_id = rep(variant_ids, each = K), k = rep(seq_len(K), nc),
                                                              beta = rep(b[[t]] * w, nc), pattern = effect_pattern)))
}

# --- phenotypes --------------------------------------------------------------------------------------------------------
.ss_bisect <- function(f, lo, hi, iters = 60L) {             # root of a non-decreasing step function f on [lo, hi]
    for (i in seq_len(iters)) { mid <- (lo + hi) / 2; if (f(mid) < 0) lo <- mid else hi <- mid }
    (lo + hi) / 2
}
.ss_std <- function(x) { s <- sd(x); if (!is.finite(s) || s == 0) rep(0, length(x)) else (x - mean(x)) / s }
# One time-to-event replicate. Cumulative hazard of person i: a_i H0(min(t, tstar)) + b_i (H0(t) - H0(tstar))+, with
# H0(t) = t^shape, a_i = exp(lp0 + g_i [effect on early]), b_i = exp(lp0 + g_i [effect on late]); nonph "none": a = b;
# "early" / "late": the genetic part (centred) acts only before / only after tstar, the median event time of the
# proportional-hazards draw, so the per-allele log hazard ratio is beta on one side and 0 on the other.
# The two smooth-or-three-piece shapes (F16) use t25 and t75, the 25 % and 75 % event-time quantiles of the
# proportional-hazards draw, and act on the centred genetic part gc through a weight w(t) (log HR(t) = beta w(t)):
#   "delayed_converging": w = 0 before t25, 1 from t25 to t75, -0.25 after t75 (Lin et al. 2020's delayed effect with
#                         converging tails; their HR 0.99 -> 0.48 -> 1.2 has the same 0 / 1 / -0.25 ratio on the log scale)
#   "smooth":             w = 1 before t25, falling linearly in log t to 0 at t75, 0 after: a continuous fading
#                         effect with no jump, so no piecewise test gains from knowing a break point.
# Both are drawn by exact inversion of the piecewise cumulative hazard (.ss_tte_piecewise). The event time is drawn
# conditional on being event-free at entry (left truncation), so delayed entry needs no rejection. A competing event
# has its own Weibull clock from entry. Censoring: uniform (entry + U(0, c)), admin (entry + c), anc_dependent
# (entry + U(0, c) exp(-q_K): the focal background's people are followed for less time). c, and the competing clock's
# scale, are solved so that the shares with the event and with the competing event are the requested ones.
.ss_sim_tte <- function(lp0, g, qK, x1, event_rate, censoring, nonph, competing_rate, shape, delayed_entry, visit = "off", visit_unit_months = 48) {
    n <- length(lp0); E <- rexp(n); U <- runif(n); E2 <- rexp(n)
    A <- numeric(n); if (delayed_entry > 0) { late <- runif(n) < delayed_entry; A[late] <- runif(sum(late)) * log(2)^(1 / shape) }
    H0 <- function(t) t^shape; H0i <- function(h) h^(1 / shape)
    Cfun <- function(lc) A + switch(censoring, uniform = exp(lc) * U, admin = exp(lc), anc_dependent = exp(lc) * U * exp(-qK))
    T2base <- (E2 / exp(0.2 * x1))^(1 / shape)
    solve <- function(Tev) {
        rate1 <- function(lc, T2) mean(Tev <= Cfun(lc) & Tev < T2)
        cstar <- function(T2) { if (mean(Tev < T2) < event_rate) return(Inf); .ss_bisect(function(lc) rate1(lc, T2) - event_rate, -40, 40) }
        if (competing_rate <= 0) { T2 <- rep(Inf, n); lc <- cstar(T2) }
        else {
            f <- function(ls) { T2 <- A + exp(ls) * T2base; lc <- cstar(T2); -(mean(T2 < Tev & T2 <= (if (is.finite(lc)) Cfun(lc) else Inf)) - competing_rate) }
            if (f(-40) >= 0 || f(40) < 0) ss_stop("time to event: cannot reach event_rate ", event_rate, " with competing_rate ", competing_rate)
            ls <- .ss_bisect(f, -40, 40); T2 <- A + exp(ls) * T2base; lc <- cstar(T2)
            if (!is.finite(lc)) { ls <- ls + 1e-6; T2 <- A + exp(ls) * T2base; lc <- cstar(T2) }
        }
        if (!is.finite(lc)) ss_stop("time to event: event_rate ", event_rate, " cannot be reached (too many competing events)")
        list(C = Cfun(lc), T2 = T2)
    }
    a <- exp(lp0 + g); Tev <- H0i(H0(A) + E / a); tstar <- tstar2 <- NA_real_
    if (nonph %in% c("delayed_converging", "smooth")) {
        s0 <- solve(Tev); ev <- Tev <= s0$C & Tev < s0$T2; qq <- stats::quantile(Tev[ev], c(0.25, 0.75), names = FALSE); tstar <- qq[1]; tstar2 <- qq[2]
        L <- log(tstar2 / tstar)
        w <- if (nonph == "delayed_converging") list(a = c(0, 1, -0.25), c = c(0, 0, 0)) else list(a = c(1, 1 + log(tstar) / L, 0), c = c(0, -1 / L, 0))
        Tev <- .ss_tte_piecewise(exp(lp0 + mean(g)), g - mean(g), A, E, shape, c(tstar, tstar2), w$a, w$c)
    } else if (nonph != "none") {
        s0 <- solve(Tev); ev <- Tev <= s0$C & Tev < s0$T2; tstar <- stats::median(Tev[ev])
        gc <- g - mean(g)                                             # the mean genetic shift stays on throughout, so the change point stays near the median event
        a <- exp(lp0 + mean(g) + if (nonph == "early") gc else 0); b <- exp(lp0 + mean(g) + if (nonph == "late") gc else 0)
        HA <- a * H0(pmin(A, tstar)) + b * pmax(H0(A) - H0(tstar), 0); tg <- HA + E; thr <- a * H0(tstar)
        Tev <- ifelse(tg <= thr, H0i(tg / a), H0i(H0(tstar) + (tg - thr) / b))
    }
    s <- solve(Tev)
    time <- pmin(Tev, s$T2, s$C); code <- ifelse(Tev <= s$C & Tev < s$T2, 1L, ifelse(s$T2 < Tev & s$T2 <= s$C, 2L, 0L))
    sc <- stats::median(time); time <- time / sc; A <- A / sc; tstar <- tstar / sc; tstar2 <- tstar2 / sc       # time unit: the median follow-up
    left <- NULL
    if (visit != "off") { vv <- .ss_tte_visits(time, code, A, pmin(s$C, s$T2) / sc, visit, visit_unit_months); time <- vv$time; left <- vv$left }
    entry <- floor(A * 1e6) / 1e6; time <- pmax(round(time, 6), entry + 1e-6)
    if (!is.null(left)) left <- pmin(pmax(round(left, 6), entry), time)
    list(time = time, event = code, entry = entry, tstar = tstar, tstar2 = tstar2, left = left)
}
# .ss_tte_visits(): interval censoring by scheduled visits (visit_detection). An event of interest is only seen at the
# first visit at or after it; the last visit before it (event-free) is kept as `left`. Visits every 3 or 6 months from
# entry; "_jitter": each visit moves by U(-1/4, 1/4) of the interval. The time unit (the median follow-up) is
# visit_unit_months months. The last contact (censoring or the competing event) also counts as a visit, so the event
# is never seen after it. Competing events and censoring stay exact (left = time).
.ss_tte_visits <- function(time, code, A, last_contact, visit, unit_months) {
    D <- switch(sub("_jitter$", "", visit), `3mo` = 3, `6mo` = 6, ss_stop("unknown visit_detection '", visit, "'")) / unit_months
    left <- time; ev <- which(code == 1L); if (!length(ev)) return(list(time = time, left = left))
    Te <- time[ev]; a <- A[ev]; j0 <- ceiling((Te - a) / D - 1e-12); j0[j0 < 1] <- 1
    if (!grepl("_jitter$", visit)) { rt <- a + j0 * D; lt <- a + (j0 - 1) * D }
    else {                                                     # candidate visits j0 - 2 .. j0 + 1 bracket the event whatever the jitter
        J <- outer(j0, -2:1, "+"); U <- matrix(runif(length(ev) * 4, -D / 4, D / 4), ncol = 4)
        Vt <- a + J * D + U; Vt[J < 1] <- NA; Vt[J == 0] <- a[row(J)[J == 0]]
        lt <- pmax(a, apply(ifelse(!is.na(Vt) & Vt < Te, Vt, -Inf), 1, max))
        rt <- apply(ifelse(!is.na(Vt) & Vt >= Te, Vt, Inf), 1, min)
    }
    time[ev] <- pmin(rt, pmax(last_contact[ev], Te)); left[ev] <- lt
    list(time = time, left = left)
}
# .ss_tte_piecewise(): event times under a cumulative hazard whose genetic log hazard ratio changes with time, by exact
# inversion. Three segments [0, b1), [b1, b2), [b2, Inf); on segment j the hazard of person i is
#   base_i exp(gc_i w_j(s)) shape s^(shape - 1),  w_j(s) = wa[j] + wc[j] log(s)
# so its integral is a power of s and inverts in closed form (k = shape + gc wc[j]; k = 0 gives a logarithm). wc[1]
# must be 0 (the first segment starts at 0). The person is event-free at entry A and needs E (Exp(1)) more hazard.
.ss_tte_piecewise <- function(base, gc, A, E, shape, brk, wa, wc) {
    if (wc[1] != 0 || length(brk) != 2L || !(brk[1] < brk[2])) ss_stop("internal: .ss_tte_piecewise needs wc[1] = 0 and two increasing break points")
    lo <- c(0, brk); hi <- c(brk, Inf); n <- length(base)
    seg <- function(j, u, v) {                                     # integral of the hazard over [u, v] within segment j
        r <- base * exp(gc * wa[j]) * shape; k <- shape + gc * wc[j]
        out <- ifelse(abs(k) > 1e-10, r * (v^k - u^k) / ifelse(abs(k) > 1e-10, k, 1), r * log(v / u)); out[v <= u] <- 0; out }
    inv <- function(j, u, h, idx) {                                # t in segment j with integral h from u
        r <- (base * exp(gc * wa[j]) * shape)[idx]; k <- (shape + gc * wc[j])[idx]
        ifelse(abs(k) > 1e-10, pmax(u^k + h * k / r, 0)^(1 / ifelse(abs(k) > 1e-10, k, 1)), u * exp(h / r)) }
    HA <- numeric(n); for (j in 1:3) { v <- pmin(A, hi[j]); HA <- HA + ifelse(A > lo[j], seg(j, rep(lo[j], n), v), 0) }
    rem <- HA + E; Tt <- rep(NA_real_, n)                          # walk the segments from time 0 on the total hazard
    for (j in 1:3) {
        cap <- if (j < 3) seg(j, rep(lo[j], n), rep(hi[j], n)) else rep(Inf, n)
        here <- is.na(Tt) & rem <= cap
        if (any(here)) Tt[here] <- inv(j, lo[j], rem[here], here)
        rem[is.na(Tt)] <- rem[is.na(Tt)] - cap[is.na(Tt)]
    }
    pmax(Tt, A)
}
# --- frailty distribution (F08c) -------------------------------------------------------------------------------------------
# The time-to-event polygenic part is the log frailty: Gaussian, following kinship, which is what the engine's GRM
# (coxme-type) model assumes. frailty_misfit replaces its DISTRIBUTION and keeps its dependence: n values are drawn from
# the other law, set to the same mean (0) and variance V as the Gaussian part, and handed out in the Gaussian part's
# rank order (a Gaussian copula), so relatives stay alike but the frailty is not log-normal.
#   gamma            frailty Gamma(1/theta, 1/theta), theta solved from trigamma(1 / theta) = V (Hsu et al. 2007's
#                    fitted family; also what a coxph gamma frailty assumes)
#   positive_stable  frailty positive stable with index alpha = 1 / sqrt(1 + 6 V / pi^2), since Var(log S) =
#                    (1 / alpha^2 - 1) pi^2 / 6 (Hougaard); the only frailty under which the marginal HR stays proportional
#   two_point        a discrete mixture: the top 20 % (by the Gaussian part's rank) carry a higher log frailty
#   heavy            log frailty t with 3 degrees of freedom (heavy tails on the log scale)
.ss_rposstable <- function(n, alpha) {                         # Laplace transform exp(-s^alpha) (Kanter / Chambers-Mallows-Stuck)
    U <- runif(n, 0, pi); E <- rexp(n)
    sin(alpha * U) / sin(U)^(1 / alpha) * (sin((1 - alpha) * U) / E)^((1 - alpha) / alpha)
}
.ss_frailty_misfit <- function(u, V, type) {
    n <- length(u); if (type == "none" || V <= 0 || n < 2) return(u)
    x <- switch(type,
        gamma = { th <- stats::uniroot(function(t) trigamma(1 / t) - V, c(1e-6, 1e6), tol = 1e-12)$root; log(rgamma(n, shape = 1 / th, rate = 1 / th)) },
        positive_stable = log(.ss_rposstable(n, 1 / sqrt(1 + 6 * V / pi^2))),
        two_point = { hi <- rank(u, ties.method = "first") > n - round(0.2 * n); as.numeric(hi) },
        heavy = rt(n, 3),
        ss_stop("unknown frailty_misfit '", type, "'"))
    x <- (x - mean(x)) / stats::sd(x) * sqrt(V)
    out <- numeric(n); out[order(u)] <- sort(x); out
}

# ss_sim_phenotypes(): all four traits for every replicate. Linear predictor shared by the traits (each on its scale):
#     baseline_anc * q_K + 0.2 x1 + 0.3 x2 + polygenic + sum over causal variants and backgrounds of beta * dose
#   polygenic = sd * standardised polygenic score (its own effects per trait and replicate), sd chosen so that the
#     score is the share h2_bg of the variance it shares with the residual: quant, mrd residual variance 1 - h2_bg;
#     binary logistic residual (variance pi^2 / 3); tte extreme-value residual on the log-time scale (pi^2 / 6).
#   quant: residual normal / skew (standardised gamma, shape 2) / heavy (standardised t, 4 df), its variance multiplied
#     by 1 + (var_anc_ratio - 1) q_K.
#   mrd: a latent score like quant (normal residual). The lowest mrd_zero_share of the sample is "negative": exactly 0
#     with probability mrd_exact_zero, else uniform on (0, 0.01). The others are positive, increasing in the latent
#     score: 0.01 + a normal(1, 0.3) shape truncated at 0, and mrd_tail_share of them carry an extra 4-6 SD.
#   binary: 1 when linear predictor + logistic noise exceeds the threshold that gives exactly `prevalence` cases
#     (a liability-threshold model whose conditional log odds ratio per allele is beta).
#   tte: .ss_sim_tte(); visit_detection other than "off" adds tte_left__r<NNN> (.ss_tte_visits); its polygenic part is the log frailty, whose distribution frailty_misfit can change (F08c,
#     .ss_frailty_misfit; "none" keeps it Gaussian and draws no extra random numbers).
# X: data.table(x1, x2); qK: true global proportion of the focal background; G: named list of n-vectors (causal part
# per trait); prs: n x (4 * reps) or NULL, columns ordered trait within replicate.
ss_sim_phenotypes <- function(iid, X, qK, G, prs, reps, baseline_anc = 0.5, h2_bg = 0.3, var_anc_ratio = 1, quant_shape = "normal",
                              mrd_zero_share = 0.75, prevalence = 0.1, event_rate = 0.18, censoring = "uniform", nonph = "none",
                              competing_rate = 0, tte_shape = 1.2, delayed_entry = 0, mrd_exact_zero = 0.5, mrd_tail_share = 0.02, frailty_misfit = "none",
                              visit_detection = "off", visit_unit_months = 48) {
    n <- length(iid); tr <- names(SS_TRAITS)
    if (h2_bg < 0 || h2_bg >= 1) ss_stop("h2_bg must be in [0, 1)")
    if (h2_bg > 0 && is.null(prs)) ss_stop("h2_bg > 0 needs background variants (m_bg > 0) to carry the polygenic part")
    if (event_rate + competing_rate >= 1) ss_stop("event_rate + competing_rate must be below 1")
    lp0 <- baseline_anc * qK + 0.2 * X$x1 + 0.3 * X$x2
    psd <- c(quant = sqrt(h2_bg), mrd = sqrt(h2_bg), binary = sqrt(h2_bg / (1 - h2_bg)) * pi / sqrt(3), tte = sqrt(h2_bg / (1 - h2_bg)) * pi / sqrt(6))
    rsd <- sqrt(1 - h2_bg) * sqrt(1 + (var_anc_ratio - 1) * qK)
    out <- vector("list", reps); stat <- vector("list", reps)
    for (r in seq_len(reps)) {
        poly <- function(t) if (h2_bg > 0) psd[[t]] * .ss_std(prs[, (r - 1L) * 4L + match(t, tr)]) else 0
        e <- switch(quant_shape, normal = rnorm(n), skew = (rgamma(n, shape = 2) - 2) / sqrt(2), heavy = rt(n, 4) / sqrt(2), ss_stop("unknown quant_shape '", quant_shape, "'"))
        quant <- lp0 + poly("quant") + G$quant + rsd * e
        z <- lp0 + poly("mrd") + G$mrd + rsd * rnorm(n)
        rk <- rank(z, ties.method = "first"); nneg <- as.integer(round(mrd_zero_share * n)); neg <- rk <= nneg
        mrd <- numeric(n); u0 <- runif(n); u1 <- runif(n); tail <- runif(n) < mrd_tail_share; ut <- runif(n, 4, 6)
        mrd[neg] <- ifelse(u0[neg] < mrd_exact_zero, 0, 0.01 * u1[neg])
        if (nneg < n) { up <- (rk[!neg] - nneg - 0.5) / (n - nneg); mrd[!neg] <- 0.01 + pmax(0, 1 + 0.3 * qnorm(up)) + ifelse(tail[!neg], 0.3 * ut[!neg], 0) }
        lb <- lp0 + poly("binary") + G$binary + rlogis(n); ncase <- as.integer(round(prevalence * n))
        binary <- as.integer(rank(-lb, ties.method = "first") <= ncase)
        ft <- poly("tte"); if (frailty_misfit != "none" && h2_bg > 0) ft <- .ss_frailty_misfit(ft, psd[["tte"]]^2, frailty_misfit)
        tt <- .ss_sim_tte(lp0 + ft, G$tte, qK, X$x1, event_rate, censoring, nonph, competing_rate, tte_shape, delayed_entry, visit_detection, visit_unit_months)
        tag <- sprintf("r%03d", r)
        o <- list(round(quant, 5), round(mrd, 6), binary, tt$time, tt$event); names(o) <- paste0(c("quant__", "mrd__", "binary__", "tte_time__", "tte_event__"), tag)
        if (delayed_entry > 0) o[[paste0("tte_entry__", tag)]] <- tt$entry
        if (visit_detection != "off") o[[paste0("tte_left__", tag)]] <- tt$left
        out[[r]] <- o
        stat[[r]] <- c(prevalence = mean(binary), event_rate = mean(tt$event == 1L), competing_rate = mean(tt$event == 2L), mrd_zero_share = mean(mrd < 0.01), tstar = tt$tstar, tstar2 = tt$tstar2)
    }
    list(pheno = as.data.table(c(list(iid = iid), unlist(out, recursive = FALSE))), realised = do.call(rbind, stat))
}

# --- marginal truth (binary and time to event) ----------------------------------------------------------------------------
# truth.tsv's beta is CONDITIONAL: the effect given every other causal variant and the polygenic part. Logistic and Cox
# effects are not collapsible, so a one-variant fit (what every method does) estimates a smaller MARGINAL effect even
# with no bias at all. ss_sim_marginal_truth() computes that marginal target by a large draw from the same generator:
#   n_draw unrelated people (global ancestry as the cell's singletons: frac_admixed admixed Dirichlet, the rest one
#   background), the cell's causal-variant frequencies (ss_sim_variants with this cell's fst / af_gap_local / maf),
#   local ancestry at each causal variant drawn from the person's global proportions (the variants are unlinked), a
#   standard-normal polygenic score, the cell's covariates and traits (ss_sim_phenotypes with every trait setting of the
#   cell: baseline, prevalence, event rate, censoring, nonph, competing events, frailty_misfit; exact event times).
#   Then for each causal variant one fit with the K per-background doses and the analysis covariates (x1, x2, sex,
#   q_2..q_K): logistic for binary, Cox (cause-specific, competing events censored) for tte. The K coefficients are
#   pooled over the causal variants (they share one conditional effect), inverse-variance weighted; their Monte Carlo
#   standard error is beta_marginal_se. A background with conditional effect 0 has marginal effect 0 (set exactly).
#   Non-proportional hazards: a Cox fit under non-PH estimates an average of the time-varying log hazard ratio weighted
#   by the event-time distribution (the event-weighted average HR of Austin et al. 2022 / Xu and O'Quigley), on the
#   cell's own censoring and follow-up, so that is the tte target of a non-PH cell.
# Value: data.table(trait, k, beta_marginal, beta_marginal_se, n_variants) for binary and tte, k = 1..K.
ss_sim_marginal_truth <- function(cell, truth, n_draw = 2e5, tte_shape = 1.2, delayed_entry = 0, chr_morgans = 1.5, af_min = 1e-4) {
    cell <- as.list(cell); K <- as.integer(cell$k_anc); nd <- as.integer(n_draw); nc <- as.integer(cell$n_causal)
    if (nd < 100L) ss_stop("marginal_n must be >= 100")
    out <- data.table(trait = character(0), k = integer(0), beta_marginal = numeric(0), beta_marginal_se = numeric(0), n_variants = integer(0))
    if (!nc || !nrow(truth)) return(out)
    old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()), add = TRUE)
    set.seed(ss_seed(cell$seed, as.integer(sub("^c", "", cell$cell_id)), 0L, 4L))   # block 0, stream 4: no dataset uses it
    q_mean <- ss_admix_mean(cell$admix_mean, K, cell$minority_share)
    adm <- runif(nd) < cell$frac_admixed; Q <- matrix(0, nd, K)
    if (any(adm)) Q[adm, ] <- .ss_rdirichlet(sum(adm), matrix(cell$admix_spread * q_mean, sum(adm), K, byrow = TRUE))
    if (any(!adm)) Q[cbind(which(!adm), sample.int(K, sum(!adm), replace = TRUE, prob = q_mean))] <- 1
    vv <- ss_sim_variants(0L, 1L, nc, K, cell$fst, cell$af_gap_local, cell$maf, cell$maf_pattern, chr_morgans, af_min)
    AF <- vv$AF[vv$variants$set == "causal", , drop = FALSE]; cid <- vv$variants$variant_id[vv$variants$set == "causal"]
    cumQ <- t(apply(Q, 1, cumsum)); cd <- array(0L, c(nd, nc, K))
    for (h in 1:2) {
        U <- matrix(runif(nd * nc), nd); bg <- matrix(1L, nd, nc); for (k in seq_len(K - 1L)) bg <- bg + (U > cumQ[, k])
        al <- matrix(runif(nd * nc) < AF[cbind(rep(seq_len(nc), each = nd), as.vector(bg))], nd)
        for (k in seq_len(K)) cd[, , k] <- cd[, , k] + (al & bg == k)
    }
    rm(U, bg, al)
    tr <- copy(truth); tr[, cpos := match(variant_id, unique(variant_id))]
    G <- lapply(setNames(names(SS_TRAITS), names(SS_TRAITS)), function(t) { b <- matrix(tr[trait == t][order(cpos, k)]$beta, K)   # K x n_causal
        g <- numeric(nd); for (k in seq_len(K)) g <- g + as.numeric(cd[, , k] %*% b[k, ]); g })
    X <- data.table(x1 = round(rnorm(nd), 4), x2 = rbinom(nd, 1L, 0.4)); sex <- sample(1:2, nd, replace = TRUE)
    prs <- if (cell$h2_bg > 0) matrix(rnorm(nd * 4L), nd) else NULL
    ph <- ss_sim_phenotypes(sprintf("m%07d", seq_len(nd)), X, Q[, K], G, prs, 1L, cell$baseline_anc, cell$h2_bg, cell$var_anc_ratio, cell$quant_shape,
                            cell$mrd_zero_share, cell$prevalence, cell$event_rate, cell$censoring, cell$nonph, cell$competing_rate, tte_shape, delayed_entry,
                            frailty_misfit = cell$frailty_misfit)$pheno
    Z <- cbind(x1 = X$x1, x2 = X$x2, sex = sex, Q[, -1, drop = FALSE])
    yb <- ph$binary__r001; tt <- ph$tte_time__r001; ee <- as.integer(ph$tte_event__r001 == 1L); en <- if (delayed_entry > 0) ph$tte_entry__r001 else NULL
    fits <- list()
    for (t in c("binary", "tte")) {
        bt <- matrix(tr[trait == t][order(cpos, k)]$beta, K)
        for (j in which(colSums(bt != 0) > 0)) {
            D <- cd[, j, ]; colnames(D) <- paste0("d", seq_len(K)); keep <- colSums(D) > 0
            M <- cbind(D[, keep, drop = FALSE], Z)
            cf <- if (t == "binary") summary(stats::glm(yb ~ M, family = stats::binomial()))$coefficients
                  else summary(if (is.null(en)) survival::coxph(survival::Surv(tt, ee) ~ M) else survival::coxph(survival::Surv(en, tt, ee) ~ M))$coefficients
            for (k in which(keep & bt[, j] != 0)) { r <- paste0("Md", k); if (r %in% rownames(cf) && is.finite(cf[r, 1]))
                fits[[length(fits) + 1L]] <- data.table(trait = t, k = k, b = cf[r, 1], se = cf[r, if (t == "binary") 2 else 3]) }
        }
    }
    if (!length(fits)) return(out)
    f <- rbindlist(fits)[is.finite(se) & se > 0]
    f[, .(beta_marginal = signif(sum(b / se^2) / sum(1 / se^2), 6), beta_marginal_se = signif(1 / sqrt(sum(1 / se^2)), 4), n_variants = .N), by = .(trait, k)][]
}
# ss_sim_add_marginal(): truth.tsv with beta_marginal and beta_marginal_se. quant and mrd: = beta (linear, collapsible),
# SE 0; binary and tte: ss_sim_marginal_truth(), computed once per cell and cached beside the cell's block folders
# (<cache_dir>/truth_marginal_<key>.tsv; the key covers every grid setting but the sizes, the cell number and the
# arguments). The draw is a pure function of the cell, so two blocks writing the cache at once write the same bytes.
ss_sim_add_marginal <- function(truth, cell, cache_dir, n_draw = 2e5, tte_shape = 1.2, delayed_entry = 0, chr_morgans = 1.5, af_min = 1e-4) {
    tr <- copy(truth); tr[, `:=`(beta_marginal = beta, beta_marginal_se = 0)]
    if (!nrow(tr) || !any(tr$trait %in% c("binary", "tte") & tr$beta != 0)) return(list(truth = tr, key = "none"))
    f <- ss_grid_factors()$factor; fk <- setdiff(f, c("n", "m_null", "m_bg", "reps_per_block", "n_blocks"))
    sig <- paste(c(SS_SIM_GENERATOR, "marginal v1", cell$cell_id, paste(fk, unlist(cell[fk]), sep = "=", collapse = ";"), n_draw, tte_shape, delayed_entry, chr_morgans, af_min), collapse = "|")
    tf <- tempfile(); writeLines(sig, tf); key <- substr(unname(tools::md5sum(tf)), 1, 12); unlink(tf)
    path <- file.path(cache_dir, paste0("truth_marginal_", key, ".tsv"))
    m <- if (file.exists(path)) ss_fread(path, colClasses = list(character = "trait")) else {
        t0 <- proc.time()[["elapsed"]]
        m <- ss_sim_marginal_truth(cell, truth, n_draw, tte_shape, delayed_entry, chr_morgans, af_min)
        ss_fwrite(m, path); ss_log(sprintf("%s: marginal truth from %d people in %.1f s, cached as %s", cell$cell_id, as.integer(n_draw), proc.time()[["elapsed"]] - t0, basename(path))); m }
    for (i in seq_len(nrow(m))) tr[trait == m$trait[i] & k == m$k[i] & beta != 0, `:=`(beta_marginal = m$beta_marginal[i], beta_marginal_se = m$beta_marginal_se[i])]
    tr[trait %in% c("binary", "tte") & beta == 0, `:=`(beta_marginal = 0, beta_marginal_se = 0)]
    miss <- tr[trait %in% c("binary", "tte") & beta != 0 & beta_marginal == beta & beta_marginal_se == 0]
    if (nrow(miss)) ss_stop(cell$cell_id, ": no marginal truth for ", nrow(miss), " binary / tte rows (", path, ")")
    list(truth = tr, key = key)
}

# --- optional: kinship estimated from the genotypes ------------------------------------------------------------------------
# ss_sim_estimate_kinship(): kinship from the observed background-variant doses with person-specific allele frequencies
# (the PC-Relate form): mu_is = sum_k qhat_ik * (observed ALT frequency of variant s on called background k);
#   kinship_ij = sum_s (g_is - 2 mu_is)(g_js - 2 mu_js) / (4 sum_s sqrt(mu_is (1 - mu_is) mu_js (1 - mu_js))).
# Pairs at or above min_kinship are kept (and every diagonal), computed in blocks of rows so that no n x n matrix exists.
# Value: data.table(i, j, kinship) with i <= j.
ss_sim_estimate_kinship <- function(bg_dose, qhat, bg_alt, bg_cnt, min_kinship = 0.04, block_rows = 2000L) {
    n <- nrow(bg_dose); mb <- ncol(bg_dose); if (mb < 100) ss_stop("estimating kinship needs at least 100 background variants (m_bg = ", mb, ")")
    pooled <- rowSums(bg_alt) / rowSums(bg_cnt); fk <- bg_alt / bg_cnt; fk[!is.finite(fk)] <- pooled[row(fk)[!is.finite(fk)]]
    MU <- qhat %*% t(fk); MU[] <- pmin(pmax(MU, 0.01), 0.99)
    Z <- matrix(as.integer(bg_dose), n, mb) - 2 * MU; S <- sqrt(MU * (1 - MU)); rm(MU)
    out <- list()
    for (lo in seq(1L, n, by = block_rows)) {
        r <- lo:min(n, lo + block_rows - 1L)
        Kb <- tcrossprod(Z[r, , drop = FALSE], Z) / (4 * tcrossprod(S[r, , drop = FALSE], S))
        w <- which(Kb >= min_kinship | col(Kb) == r[row(Kb)], arr.ind = TRUE); i <- r[w[, 1]]; j <- w[, 2]; keep <- i <= j
        out[[length(out) + 1L]] <- data.table(i = i[keep], j = j[keep], kinship = Kb[w][keep])
    }
    d <- rbindlist(out); setorder(d, i, j); d[]
}

# --- one dataset ---------------------------------------------------------------------------------------------------------
# ss_simulate_block(cell, block, out_dir, ...): simulate the dataset of one grid cell and one replicate block.
#   cell      one row of the grid (list or one-row data.table with cell_id and the factors of lib/grid_factors.tsv)
#   block     1..n_blocks
#   out_dir   the dataset folder (<run>/data/<cell_id>/b<BBB>, see ss_data_dir())
#   Arguments beyond the grid (each recorded in dataset.meta.tsv as sim.<name>):
#   gen_admix        generations since admixture (10): mean tract length 1 / gen_admix Morgans
#   delayed_entry    share of people who enter late (0); when > 0, pheno.tsv.gz also has tte_entry__r<NNN>
#   estimate_kinship write kinship_est.tsv (ss_sim_estimate_kinship) beside the true kinship.tsv (FALSE)
#   kinship_est_min  smallest estimated kinship kept (0.04)
#   chr_morgans (1.5), tte_shape (1.2), mrd_exact_zero (0.5), mrd_tail_share (0.02), af_min (1e-4)
#   chunk_variants   variants drawn and written at a time (256); part of the dataset's definition, see ss_sim_genotypes()
#   visit_unit_months  the time unit (the median follow-up) in months, which places the visits of visit_detection (48)
#   marginal_n       people in the large draw behind truth.tsv's beta_marginal (200,000; ss_sim_add_marginal), cached
#                    per cell in the folder above out_dir
#   force            simulate again even when the folder is already finished
# Seeds: ss_seed(cell$seed, cell number, block, 1) for people, variants and genotypes, stream 2 for the phenotypes: the
# dataset is a pure function of (grid row, block, the arguments above), on any machine.
# Value (invisible): the dataset folder.
ss_simulate_block <- function(cell, block, out_dir, gen_admix = 10, delayed_entry = 0, estimate_kinship = FALSE, kinship_est_min = 0.04,
                              chr_morgans = 1.5, tte_shape = 1.2, mrd_exact_zero = 0.5, mrd_tail_share = 0.02, af_min = 1e-4,
                              chunk_variants = 256L, visit_unit_months = 48, marginal_n = 2e5, force = FALSE) {
    cell <- as.list(cell); block <- as.integer(block); t0 <- proc.time()[["elapsed"]]
    miss <- setdiff(ss_grid_cols(), names(cell)); if (length(miss)) ss_stop("the cell lacks grid column(s): ", paste(miss, collapse = ", "))
    if (any(lengths(cell[ss_grid_cols()]) != 1L)) ss_stop("ss_simulate_block takes exactly one grid row")
    if (is.na(block) || block < 1L || block > cell$n_blocks) ss_stop("block ", block, " is not in 1..n_blocks (", cell$n_blocks, ")")
    if (!grepl("^c[0-9]{5}$", cell$cell_id)) ss_stop("cell_id '", cell$cell_id, "' is not c<5 digits>")
    if (delayed_entry < 0 || delayed_entry >= 1) ss_stop("delayed_entry must be in [0, 1)")
    if (file.exists(file.path(out_dir, "_DONE")) && !force) {
        prob <- ss_validate_dataset(out_dir, deep = FALSE)
        if (!length(prob)) { ss_log("dataset ", out_dir, " is already finished: nothing to do (force = TRUE simulates it again)"); return(invisible(out_dir)) }
        ss_warn("dataset ", out_dir, " has _DONE but is not valid (", prob[1], "): simulating it again")
    }
    if (dir.exists(out_dir)) unlink(file.path(out_dir, c(SS_DATASET_FILES, "hapdose_obs.bin", "kinship_est.tsv", "_DONE")))
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    cell_index <- as.integer(sub("^c", "", cell$cell_id)); K <- as.integer(cell$k_anc)
    seed1 <- ss_seed(cell$seed, cell_index, block, 1L); seed2 <- ss_seed(cell$seed, cell_index, block, 2L)
    q_mean <- ss_admix_mean(cell$admix_mean, K, cell$minority_share)
    if (length(q_mean) != K) ss_stop("admix_mean has ", length(q_mean), " values, k_anc is ", K)
    reps <- as.integer(cell$reps_per_block); m_bg <- as.integer(cell$m_bg); tr <- names(SS_TRAITS)
    if (cell$h2_bg > 0 && m_bg < 1L) ss_stop("h2_bg > 0 needs m_bg > 0")
    # stream 2, first part: the polygenic weights (drawn before the genotype pass, which accumulates the scores)
    set.seed(seed2); W <- if (cell$h2_bg > 0) matrix(rnorm(m_bg * 4L * reps), m_bg) else NULL; rng2 <- .Random.seed
    # stream 1: people, variants, genotypes
    set.seed(seed1)
    pp <- ss_sim_people(cell$n, q_mean, cell$admix_spread, cell$frac_admixed, cell$fam_share, cell$fam_structure, cell$rel_degree, cell$fam_minority_enrich)
    vv <- ss_sim_variants(m_bg, cell$m_null, cell$n_causal, K, cell$fst, cell$af_gap_local, cell$maf, cell$maf_pattern, chr_morgans, af_min)
    n <- as.integer(cell$n); m <- nrow(vv$variants)
    X <- data.table(x1 = round(rnorm(n), 4), x2 = rbinom(n, 1L, 0.4))
    ss_log(sprintf("%s block %d: n %d (%d in %d families, %d simulated), m %d, K %d, seed %d", cell$cell_id, block, n, pp$n_family_people, pp$n_families, nrow(pp$people), m, K, seed1))
    gg <- ss_sim_genotypes(pp, vv, out_dir, gen_admix, cell$la_error, cell$dosage_noise, W, chunk_variants, keep_bg_dose = estimate_kinship)
    t1 <- proc.time()[["elapsed"]]
    # tables
    ps <- pp$people[match(pp$sample_id, id)]; Q <- pp$Q[pp$sample_id, , drop = FALSE]
    iid <- sprintf("s%06d", seq_len(n)); idmap <- rep("0", nrow(pp$people)); idmap[pp$sample_id] <- iid
    group <- ifelse(apply(Q, 1, max) > 1 - 1e-9, paste0("G", max.col(Q, ties.method = "first")), "MIX")
    samples <- data.table(iid = iid, fid = sprintf("f%06d", ps$fam), pid = ifelse(ps$fa > 0L, idmap[pmax(ps$fa, 1L)], "0"), mid = ifelse(ps$mo > 0L, idmap[pmax(ps$mo, 1L)], "0"),
                          sex = ps$sex, group = group, in_family = as.integer(ps$fam_type != "single"), fam_type = ps$fam_type)
    for (k in seq_len(K)) set(samples, j = paste0("q_", k), value = Q[, k])
    for (k in seq_len(K)) set(samples, j = paste0("qhat_", k), value = gg$qhat[, k])
    samples[, `:=`(x1 = X$x1, x2 = X$x2)]
    variants <- copy(vv$variants)
    for (k in seq_len(K)) set(variants, j = paste0("af_", k), value = round(vv$AF[, k], 6))
    variants[, af_obs := round(gg$af_obs, 6)]
    cid <- variants$variant_id[variants$set == "causal"]
    truth <- ss_sim_effects(cid, K, cell$effect_pattern, cell$effect_quant, cell$effect_binary, cell$effect_tte, cell$maf)
    G <- lapply(setNames(tr, tr), function(t) { if (!length(cid)) return(numeric(n)); b <- matrix(truth[trait == t]$beta, K)   # K x n_causal
        g <- numeric(n); for (k in seq_len(K)) g <- g + as.numeric(gg$cd[, , k] %*% b[k, ]); g })
    # stream 2, second part: the phenotypes
    assign(".Random.seed", rng2, envir = globalenv())
    ph <- ss_sim_phenotypes(iid, X, Q[, K], G, gg$prs, reps, cell$baseline_anc, cell$h2_bg, cell$var_anc_ratio, cell$quant_shape, cell$mrd_zero_share,
                            cell$prevalence, cell$event_rate, cell$censoring, cell$nonph, cell$competing_rate, tte_shape, delayed_entry, mrd_exact_zero, mrd_tail_share,
                            cell$frailty_misfit, cell$visit_detection, visit_unit_months)
    mt <- ss_sim_add_marginal(truth, cell, dirname(normalizePath(out_dir)), marginal_n, tte_shape, delayed_entry, chr_morgans, af_min); truth <- mt$truth
    gcol <- cell[ss_grid_cols()]; names(gcol) <- paste0("grid.", names(gcol))
    rl <- colMeans(ph$realised, na.rm = TRUE)
    meta <- c(list(cell_id = cell$cell_id, block = block, seed = seed1, n = n, m = m, K = K, anc_labels = paste0("anc", seq_len(K), collapse = ","),
                   groups = paste(sort(unique(group)), collapse = ","), reps = reps, traits = paste(tr, collapse = ","), covariates = "x1,x2,sex",
                   dosage_noise = cell$dosage_noise, la_error = cell$la_error, generator = SS_SIM_GENERATOR), gcol,
              list(sim.seed_pheno = seed2, sim.gen_admix = gen_admix, sim.delayed_entry = delayed_entry, sim.chr_morgans = chr_morgans, sim.tte_shape = tte_shape, sim.visit_unit_months = visit_unit_months, sim.marginal_n = marginal_n, sim.marginal_key = mt$key,
                   sim.mrd_exact_zero = mrd_exact_zero, sim.mrd_tail_share = mrd_tail_share, sim.af_min = af_min, sim.chunk_variants = chunk_variants, sim.estimate_kinship = as.integer(estimate_kinship),
                   sim.q_mean = paste(signif(q_mean, 8), collapse = ","), sim.q_mean_family = paste(signif(pp$q_mean_family, 8), collapse = ","),
                   sim.q_mean_single = paste(signif(pp$q_mean_single, 8), collapse = ","), sim.fam_templates = paste(names(pp$mix), collapse = ","),
                   sim.n_families = pp$n_families, sim.n_family_people = pp$n_family_people, sim.n_simulated = nrow(pp$people),
                   sim.related_pairs = sum(pp$kinship$i < pp$kinship$j), sim.q_mean_realised = paste(signif(colMeans(Q), 6), collapse = ","),
                   sim.la_error_realised = signif(gg$la_error_realised, 6), sim.dosage_r2_realised = signif(gg$dosage_r2_realised, 6),
                   sim.prevalence_realised = signif(rl[["prevalence"]], 6), sim.event_rate_realised = signif(rl[["event_rate"]], 6),
                   sim.competing_rate_realised = signif(rl[["competing_rate"]], 6), sim.mrd_zero_share_realised = signif(rl[["mrd_zero_share"]], 6),
                   sim.pheno_extra_columns = if (delayed_entry > 0 || cell$visit_detection != "off") paste(c(if (delayed_entry > 0) "tte_entry", if (cell$visit_detection != "off") "tte_left"), collapse = ",") else "none",
                   sim.tte_change_point = if (cell$nonph == "none") "none" else if (cell$nonph %in% c("early", "late")) paste(signif(ph$realised[, "tstar"], 6), collapse = ",")
                                           else paste(signif(ph$realised[, "tstar"], 6), signif(ph$realised[, "tstar2"], 6), sep = "/", collapse = ",")))
    ss_write_dataset_tables(out_dir, meta, samples, variants, truth, pp$kinship, ph$pheno)
    if (estimate_kinship) ss_fwrite(ss_sim_estimate_kinship(gg$bg_dose, gg$qhat, gg$bg_alt, gg$bg_cnt, kinship_est_min), file.path(out_dir, "kinship_est.tsv"))
    ss_finish_dataset(out_dir)
    t2 <- proc.time()[["elapsed"]]
    ss_log(sprintf("%s block %d: done in %.1f s (genotypes %.1f s, tables + phenotypes + validation %.1f s): %s", cell$cell_id, block, t2 - t0, t1 - t0, t2 - t1, out_dir))
    invisible(out_dir)
}
