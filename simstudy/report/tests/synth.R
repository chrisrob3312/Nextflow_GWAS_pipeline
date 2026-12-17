# simstudy/report/tests/synth.R: a SYNTHETIC run directory with result tables whose properties are known, for the
# tests of report/ (and for looking at the plots before the real study exists). No model is fitted: p-values are drawn
# from stated distributions. Every figure made from it is of made-up numbers.
#   rp_make_synth(run_dir, m_null = 2000, m_causal = 50, blocks = 2, reps = 2, seed = 1)
# Cells (grid.tsv): c00001 centre (relatives 15 %), c00002 fam_share 0, c00003 fam_share 0.5, c00004 maf 0.005,
#   c00005 special: nothing to correct (no relatives, equal frequencies, common variant).
# Methods and what is planted:
#   eng.mega.base      EXACT in every cell: null p = (i - 0.5) / m (so 5 % are below 0.05, lambda = 1), 60 % of the causal p = 1e-9, the rest 0.5
#                      (power 0.6 at every level); estimates = truth + N(0, se): coverage 95 %
#   eng.mega.melded    = base where there are no relatives (c00002, c00005); elsewhere the p of tests with |z| > 2 move a little; rule_spa set
#   eng.mega.double    null z ~ N(0, 1.5^2) where relatives exist: the stacked negative control
#   eng.mega.spa#c1/#c2/#c3   calibrated (a cutoff sweep)
#   cmp.plink2.mega    null z ~ N(0, 1.3^2) where relatives exist (rate 0.132 at 0.05); causal z ~ 1.3 x N(0.85 mu, 1): more
#                      nominal power than the calibrated comparator, less at matched type I error
#   cmp.genesis.mega   calibrated: null z ~ N(0, 1), causal z ~ N(mu, 1), mu = 4
#   cmp.regenie.mega   not_installed; cmp.gate.mega not_applicable; cmp.saige.mega failed:boom
#   eng.strat.base (strata G1, G2), meta.fe@eng.strat.base, meta.re2@eng.strat.base   calibrated
#   eng.la.base, eng.la.melded (mode B: joint, anc1..anc3, total)   calibrated; anc3 estimates biased by +0.05 in eng.la.base
rp_make_synth <- function(run_dir, m_null = 2000L, m_causal = 50L, blocks = 2L, reps = 2L, seed = 1L, traits = c("quant", "binary"), mu = 4) {
    set.seed(seed); K <- 3L
    f0 <- ss_grid_factors(); cen <- setNames(as.list(f0$centre), f0$factor)
    cell <- function(design, stepped, ...) { x <- cen; ch <- list(...); x[names(ch)] <- lapply(ch, as.character); c(list(design = design, stepped = stepped), x) }
    g <- data.table::rbindlist(list(cell("centre", "none"), cell("oat", "fam_share", fam_share = 0), cell("oat", "fam_share", fam_share = 0.5), cell("oat", "maf", maf = 0.005),
                                    cell("special", "fam_share+maf_pattern", fam_share = 0, maf_pattern = "similar")))
    g[, `:=`(n_blocks = as.character(blocks), reps_per_block = as.character(reps), m_null = as.character(m_null), n_causal = as.character(m_causal))]
    g <- cbind(cell_id = ss_cell_id(seq_len(nrow(g))), g); data.table::setcolorder(g, ss_grid_cols(f0))
    ss_fwrite(g, file.path(run_dir, "grid.tsv")); grid <- ss_read_grid(file.path(run_dir, "grid.tsv"))
    m <- m_null + m_causal + 5L
    variants <- data.table::data.table(variant_id = sprintf("v%06d", seq_len(m)), chr = 1L, pos = seq_len(m) * 100L, set = rep(c("null", "causal", "bg"), c(m_null, m_causal, 5L)),
                                       af_1 = 0.10, af_2 = 0.20, af_3 = 0.30, af_obs = 0.2)
    vn <- variants$variant_id[variants$set == "null"]; vc <- variants$variant_id[variants$set == "causal"]
    bt <- c(quant = 0.5, mrd = 0.5, binary = 0.4, tte = 0.3)
    truth <- data.table::CJ(trait = names(SS_TRAITS), variant_id = vc, k = seq_len(K), sorted = FALSE)[, `:=`(beta = bt[trait], pattern = "shared")]
    samples <- data.table::data.table(iid = sprintf("s%03d", 1:40), fid = sprintf("s%03d", 1:40), pid = "0", mid = "0", sex = 1L, group = rep(c("G1", "G2"), 20), in_family = 0L, fam_type = "single",
                                      q_1 = 0.5, q_2 = 0.3, q_3 = 0.2, qhat_1 = 0.5, qhat_2 = 0.3, qhat_3 = 0.2)
    p2 <- function(z) 2 * stats::pnorm(-abs(z))
    for (ci in seq_len(nrow(grid))) for (b in seq_len(blocks)) {
        cid <- grid$cell_id[ci]; rel <- grid$fam_share[ci] > 0
        dd <- ss_data_dir(run_dir, cid, b); dir.create(dd, recursive = TRUE, showWarnings = FALSE)
        ss_fwrite(variants, file.path(dd, "variants.tsv")); ss_fwrite(truth, file.path(dd, "truth.tsv")); ss_fwrite(samples, file.path(dd, "samples.tsv")); writeLines("synthetic", file.path(dd, "_DONE"))
        out <- list(engine_A = list(), engine_B = list(), cmp_r = list(), cmp_ext = list(), meta = list()); calls <- out
        add <- function(group, method, trait, r, mode, analysis, d, status = "ok") {
            keys <- list(cell_id = cid, block = b, rep = r, method_id = method, trait = trait, mode = mode, analysis = analysis, runtime_sec = round(stats::runif(1, 0.5, 2), 3))
            res <- if (status == "ok") ss_finalize(d, keys) else ss_status_rows(status, keys)
            out[[group]][[length(out[[group]]) + 1L]] <<- res
            calls[[group]][[length(calls[[group]]) + 1L]] <<- data.table::data.table(cell_id = cid, block = b, rep = r, method_id = method, trait = trait, mode = mode, analysis = analysis, status = status,
                n_rows = nrow(res), n_ok = sum(res$status == "ok"), runtime_sec = keys$runtime_sec, seed = 1L, started = "2026-01-01 00:00:00", node = "synthetic")
        }
        tot <- function(pn, pc, test = "total", stratum = "ALL", bias = 0, se = 0.1, tr = "quant", rule = NULL, p_base = NULL) {
            d <- data.table::data.table(variant_id = c(vn, vc), test = test, p = c(pn, pc), stratum = stratum, beta = c(stats::rnorm(m_null, 0, se), bt[[tr]] + bias + stats::rnorm(m_causal, 0, se)), se = se)
            if (!is.null(rule)) d[, `:=`(rule_spa = rule, p_base = p_base)]
            d
        }
        for (tr in traits) for (r in seq_len(reps)) {
            pn0 <- sample((seq_len(m_null) - 0.5) / m_null); pc0 <- sample(rep(c(1e-9, 0.5), c(round(0.6 * m_causal), m_causal - round(0.6 * m_causal))))
            add("engine_A", "eng.mega.base", tr, r, "A", "mega", tot(pn0, pc0, tr = tr))
            pm <- c(pn0, pc0); z <- stats::qnorm(pm / 2, lower.tail = FALSE); fire <- as.integer(z > 2)
            if (rel) pm <- ifelse(fire == 1L, pmin(1, pm * exp(stats::rnorm(length(pm), 0, 0.05))), pm)
            add("engine_A", "eng.mega.melded", tr, r, "A", "mega", tot(pm[seq_len(m_null)], pm[-seq_len(m_null)], tr = tr, rule = fire, p_base = c(pn0, pc0)))
            add("engine_A", "eng.mega.double", tr, r, "A", "mega", tot(p2(stats::rnorm(m_null, 0, if (rel) 1.5 else 1)), p2(stats::rnorm(m_causal, mu)), tr = tr))
            for (tg in c("c1", "c2", "c3")) { pb <- stats::runif(m_null + m_causal); cv <- as.numeric(sub("c", "", tg))
                add("engine_A", paste0("eng.mega.spa#", tg), tr, r, "A", "mega", tot(pb[seq_len(m_null)], p2(stats::rnorm(m_causal, mu)), tr = tr, rule = as.integer(stats::qnorm(pb / 2, lower.tail = FALSE) > cv),
                                                                                      p_base = c(pb[seq_len(m_null)], rep(NA_real_, m_causal)))) }
            st <- data.table::rbindlist(lapply(c("G1", "G2"), function(s) tot(stats::runif(m_null), p2(stats::rnorm(m_causal, mu / sqrt(2))), stratum = s, tr = tr, se = 0.14)))
            add("engine_A", "eng.strat.base", tr, r, "A", "stratum", st)
            add("meta", "meta.fe@eng.strat.base", tr, r, "A", "meta", tot(stats::runif(m_null), p2(stats::rnorm(m_causal, mu)), test = "fe", tr = tr))
            add("meta", "meta.re2@eng.strat.base", tr, r, "A", "meta", tot(stats::runif(m_null), p2(stats::rnorm(m_causal, mu - 0.3)), test = "re2", tr = tr)[, `:=`(beta = NA_real_, se = NA_real_)])
            add("cmp_r", "cmp.genesis.mega", tr, r, "A", "mega", tot(p2(stats::rnorm(m_null)), p2(stats::rnorm(m_causal, mu)), tr = tr))
            add("cmp_ext", "cmp.plink2.mega", tr, r, "A", "mega", tot(p2(stats::rnorm(m_null, 0, if (rel) 1.3 else 1)), p2((if (rel) 1.3 else 1) * stats::rnorm(m_causal, (if (rel) 0.85 else 1) * mu)), tr = tr))
            add("cmp_ext", "cmp.regenie.mega", tr, r, "A", "mega", NULL, "not_installed")
            add("cmp_r", "cmp.gate.mega", tr, r, "A", "mega", NULL, "not_applicable")
            add("cmp_ext", "cmp.saige.mega", tr, r, "A", "mega", NULL, "failed:boom")
            for (meth in c("eng.la.base", "eng.la.melded")) {
                la <- data.table::rbindlist(c(list(tot(stats::runif(m_null), p2(stats::rnorm(m_causal, mu)), test = "joint", tr = tr)[, `:=`(beta = NA_real_, se = NA_real_)], tot(stats::runif(m_null), p2(stats::rnorm(m_causal, mu)), test = "total", tr = tr)),
                    lapply(1:3, function(k) tot(stats::runif(m_null), p2(stats::rnorm(m_causal, mu / 2)), test = paste0("anc", k), tr = tr, se = 0.2, bias = if (k == 3 && meth == "eng.la.base") 0.05 else 0))))
                add("engine_B", meth, tr, r, "B", "la", la)
            }
        }
        rd <- ss_results_dir(run_dir, cid, b)
        for (gname in names(out)) { ss_write_results(data.table::rbindlist(out[[gname]]), file.path(rd, paste0(gname, ".results.tsv.gz"))); ss_fwrite(data.table::rbindlist(calls[[gname]]), file.path(rd, paste0(gname, ".calls.tsv"))) }
    }
    invisible(run_dir)
}

# rp_make_synth_readouts(run_dir, marginal = TRUE): ONE cell, one block, one replicate, trait quant, method eng.la.base
# (mode B, K = 3), every p and estimate set by hand so the read-outs have known answers (test_report.R checks them):
#   causal v1-v20 pattern shared (beta 0.5 on backgrounds 1-3); v21-v40 pattern focal (0.5 on background 1 only).
#   truth.tsv carries beta_marginal = 0.8 x beta when marginal = TRUE (the marginal, non-collapsible effect; finding S9).
#   joint:  shared 1e-10; focal v21-v30 1e-10, v31-v40 0.5; null 0.5 except the first two null variants 1e-10.
#   total:  causal p as joint, beta +0.4 except v1-v3 -0.4 (wrong sign); null p 0.5, beta 0.
#   anc1:   shared 1e-6 (beta 0.4); focal v21-v30 1e-6 (0.4), v31-v40 0.5; the two null variants that pass joint 1e-3.
#   anc2:   shared 1e-6 (0.4); focal v21-v25 1e-3 (false claims), v31-v33 1e-3 (gated out: joint failed); else 0.5.
#   anc3:   shared 1e-6 with beta 0.4, except v1-v4 -0.4 (right background, wrong sign); focal 0.5.
# Expected at alpha 1e-4 (level-2 cut 0.05 / 3): total: 30 of 40 rejected, 27 right-signed, 3 wrong (dir power 0.675,
# sign error 0.1); power on total: shared 1, focal 0.5; background_effect 70 / 80, background_null 0 / 40 (8 / 40 at
# 0.01). Claims: causal 30 level-1 variants, 75 claims, 5 false, 4 wrong-signed; null 2 level-1, 2 claims, 2 false.
rp_make_synth_readouts <- function(run_dir, marginal = TRUE, m_null = 100L) {
    K <- 3L; f0 <- ss_grid_factors(); g <- as.data.table(c(list(cell_id = "c00001", design = "centre", stepped = "none"), setNames(as.list(f0$centre), f0$factor)))
    g[, `:=`(n_blocks = "1", reps_per_block = "1", m_null = as.character(m_null), n_causal = "40")]; data.table::setcolorder(g, ss_grid_cols(f0)); ss_fwrite(g, file.path(run_dir, "grid.tsv"))
    m <- m_null + 40L
    v <- data.table::data.table(variant_id = sprintf("v%06d", seq_len(m)), chr = 1L, pos = seq_len(m) * 100L, set = rep(c("causal", "null"), c(40L, m_null)), af_1 = 0.2, af_2 = 0.2, af_3 = 0.2, af_obs = 0.2)
    vc <- v$variant_id[1:40]; vn <- v$variant_id[41:m]
    truth <- data.table::CJ(trait = "quant", variant_id = vc, k = seq_len(K), sorted = TRUE)
    truth[, pattern := ifelse(match(variant_id, vc) <= 20L, "shared", "focal")]
    truth[, beta := ifelse(pattern == "shared" | k == 1L, 0.5, 0)]
    if (marginal) truth[, beta_marginal := 0.8 * beta]
    smp <- data.table::data.table(iid = sprintf("s%03d", 1:30), fid = sprintf("s%03d", 1:30), pid = "0", mid = "0", sex = 1L, group = "G1", in_family = 0L, fam_type = "single",
                                  q_1 = 1 / 3, q_2 = 1 / 3, q_3 = 1 / 3, qhat_1 = 1 / 3, qhat_2 = 1 / 3, qhat_3 = 1 / 3)
    dd <- ss_data_dir(run_dir, "c00001", 1); dir.create(dd, recursive = TRUE, showWarnings = FALSE)
    ss_fwrite(v, file.path(dd, "variants.tsv")); ss_fwrite(truth, file.path(dd, "truth.tsv")); ss_fwrite(smp, file.path(dd, "samples.tsv")); writeLines("synthetic", file.path(dd, "_DONE"))
    i <- seq_len(40L); sh <- i <= 20L; fp <- i >= 21L & i <= 30L
    pc <- ifelse(sh | fp, 1e-10, 0.5); pn <- c(1e-10, 1e-10, rep(0.5, m_null - 2L))
    rows <- list(
        data.table::data.table(variant_id = c(vc, vn), test = "joint", p = c(pc, pn), beta = NA_real_, se = NA_real_),
        data.table::data.table(variant_id = c(vc, vn), test = "total", p = c(pc, rep(0.5, m_null)), beta = c(ifelse(i <= 3L, -0.4, 0.4), rep(0, m_null)), se = 0.1),
        data.table::data.table(variant_id = c(vc, vn), test = "anc1", p = c(ifelse(sh | fp, 1e-6, 0.5), ifelse(pn < 1e-3, 1e-3, 0.5)), beta = c(rep(0.4, 40), rep(0, m_null)), se = 0.1),
        data.table::data.table(variant_id = c(vc, vn), test = "anc2", p = c(ifelse(sh, 1e-6, ifelse(i %in% c(21:25, 31:33), 1e-3, 0.5)), rep(0.5, m_null)), beta = c(ifelse(sh, 0.4, 0.1), rep(0, m_null)), se = 0.1),
        data.table::data.table(variant_id = c(vc, vn), test = "anc3", p = c(ifelse(sh, 1e-6, 0.5), rep(0.5, m_null)), beta = c(ifelse(i <= 4L, -0.4, ifelse(sh, 0.4, 0)), rep(0, m_null)), se = 0.1))
    keys <- list(cell_id = "c00001", block = 1L, rep = 1L, method_id = "eng.la.base", trait = "quant", mode = "B", analysis = "la", runtime_sec = 1)
    res <- ss_finalize(data.table::rbindlist(rows), keys)
    rd <- ss_results_dir(run_dir, "c00001", 1)
    ss_write_results(res, file.path(rd, "engine_B.results.tsv.gz"))
    ss_fwrite(data.table::data.table(cell_id = "c00001", block = 1L, rep = 1L, method_id = "eng.la.base", trait = "quant", mode = "B", analysis = "la", status = "ok", n_rows = nrow(res), n_ok = nrow(res),
                                     runtime_sec = 1, seed = 1L, started = "2026-01-01 00:00:00", node = "synthetic"), file.path(rd, "engine_B.calls.tsv"))
    invisible(run_dir)
}
