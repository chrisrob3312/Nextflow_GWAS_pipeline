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
