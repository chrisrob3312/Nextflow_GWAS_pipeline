#!/usr/bin/env Rscript
# ============================================================================
# sim_tte_grid.R: one cell of the time-to-event (and MRD) simulation grid, all its replicates
# ============================================================================
# What this is for (docs/methods/TTE_SIMULATIONS.md has the full story, in plain language):
# the pipeline's time-to-event adaptation of Tractor (bin/tractor_model.R) is tested here with PLANTED
# effects, in 3-way and 2-way admixed cohorts, at event fractions down to 5 %. Every statistic is the
# pipeline's own code: cox_ops() for the Cox null, test_variant_tractor() for the Tractor test (one-step
# BETA = V^-1 U, SPA p-values, P_JOINT with its refit, P_JOINT_ACAT, Q_het), spa_prepare() / spa_p1() for
# the saddlepoint, se_from_p() for the p-consistent SE. Next to it, the EXACT answer: survival::coxph refits
# (or lm for MRD), so the two can be compared replicate by replicate.
#
# Usage
#   Rscript tests/sim/sim_tte_grid.R --list-cells [--families A,B,C,D,E,F] [--quick]
#       prints the manifest of grid cells (one row per cell, tab-separated) to standard output
#   Rscript tests/sim/sim_tte_grid.R --family A --cell-id 3 --out <dir> [--quick] [--reps R] [--seed S]
#       runs that cell's replicates and writes <dir>/cells/A/A_0003.rds
#   --quick: the reduced grid with about a tenth of the replicates (a check that all runs on the cluster);
#   --smoke: the quick grid with 3 replicates (tests/test_tte_sims.sh)
#
# Families (what each one asks)
#   A  bias and coverage of BETA_<anc>: one-step (pipeline) vs exact coxph, per ancestry background
#   B  null calibration at low event fractions: drives the existing tests/sim/sim_tractor.R
#   C  proportional hazards: cox.zph on the exact refit when the genetic HR changes over time
#   D  Tractor vs ancestry-stratified GWAS + meta-analysis, in a mixed admixed + homogeneous cohort
#   E  survival power curves
#   F  MRD (quantitative) power
# ============================================================================
suppressPackageStartupMessages({ library(survival); library(Matrix) })

# ---------------------------------------------------------------------------
# 0. Command line (base R only, so the script runs anywhere R and survival run)
# ---------------------------------------------------------------------------
argv <- commandArgs(TRUE)
flag <- function(name) any(argv == name)
value <- function(name, default = NULL) {
    i <- which(argv == name)
    if (length(i) == 0) return(default)
    if (i[1] == length(argv)) stop("option ", name, " needs a value")
    argv[i[1] + 1]
}
SMOKE    <- flag("--smoke")                 # the test's grid: the quick cells with 3 replicates (B: one block of 4000 variants)
QUICK    <- flag("--quick") || SMOKE
families <- strsplit(value("--families", "A,B,C,D,E,F"), ",")[[1]]
FAMILY   <- value("--family")
CELL_ID  <- as.integer(value("--cell-id", NA))
OUT      <- value("--out")
REPS_ARG <- as.integer(value("--reps", NA))
SEED0    <- as.integer(value("--seed", 20261210))

# Where this script lives: tests/sim/ of a repo copy (or of the run's code snapshot); sim_common.R sources
# bin/tractor_model.R from ../../bin relative to that
SIM_DIR <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
                   if (length(f)) dirname(normalizePath(f[1])) else "tests/sim" })

# ---------------------------------------------------------------------------
# 1. The grid: every family's cells. One row = one cell = one array task.
# ---------------------------------------------------------------------------
# MAF scenarios: ALT frequency on the FOCAL background, on EUR, and on the third background.
# Focal = AMR for LAT3, AFR for CAR3 and AFAM2 (the background whose effect is studied).
MAF_SCEN <- data.frame(
    maf = c("S1", "S2", "S3", "S4"),
    label = c("focal .20 / EUR .05", "focal .10 / EUR .01", "equal .10 / .10", "focal .05 / EUR .20"),
    q_focal = c(0.20, 0.10, 0.10, 0.05), q_eur = c(0.05, 0.01, 0.10, 0.20), q_third = c(0.10, 0.05, 0.10, 0.10),
    stringsAsFactors = FALSE)

# MRD level shares: the pipeline's mrd_level has FIXED clinical cut points (level 1 < 0.01 %, 2 0.01-0.099 %,
# 3 0.1-0.99 %, 4 >= 1 %; slurm/submit_gwas_array.sh header), and most patients sit in level 1. Family F cuts the
# simulated continuous outcome at the quantiles that give these shares, so the "4-level MRD" analysis carries as little
# information as the real one (four equal-sized levels would carry the most, and would flatter its power).
# PLACEHOLDER shares, to be confirmed by the owner from her data: level 1 = 0.74 (her 25-27 % MRD-positive at the
# end of induction, as bin/make_synthetic_clinical.R --mrd-pos 0.26); levels 2-4 split the positives as that
# generator's log10(MRD %) ~ N(-1, 0.8) truncated to [-2, 2] does (44 %, 44 %, 12 % of them).
MRD_LEVEL_PROPS <- c(0.74, 0.115, 0.115, 0.03)
stopifnot(length(MRD_LEVEL_PROPS) == 4, abs(sum(MRD_LEVEL_PROPS) - 1) < 1e-9, all(MRD_LEVEL_PROPS > 0))

# Rough seconds per replicate on one core per 1000 people (measured locally, 10 Dec 2026), used
# only to print an expected wall time and to set each array's --time
sec_per_rep <- function(family, n) {
    base <- switch(family, A = 0.25, C = 0.30, D = 0.90, E = 0.15, F = 0.05, 0.2)
    base * pmax(1, n / 1000)
}

grid_family <- function(fam, quick) {
    g <- switch(fam,
        A = {
            eff <- data.frame(eff = c("focal", "focal", "focal", "equal", "opposite"), hr = c(1.2, 1.5, 2.0, 1.5, 1.5))
            g <- merge(expand.grid(model = c("LAT3", "CAR3", "AFAM2"), n = c(1000, 3000), ev = c(0.60, 0.30, 0.18, 0.10, 0.05),
                                   stringsAsFactors = FALSE), eff)
            g$maf <- "S1"; g$reps <- 300
            if (quick) { g <- g[g$model %in% c("LAT3", "AFAM2") & g$n == 1000 & g$ev %in% c(0.30, 0.05) &
                                ((g$eff == "focal" & g$hr == 1.5) | g$eff == "opposite"), ]; g$reps <- 30 }
            g
        },
        B = {
            # sim_tractor.R's grid: n x event fraction x base MAF, each split into shards (different seeds) so that one
            # task stays well under an hour on one core; nv = variants per shard (measured 10 Dec: about 0.04 s per
            # variant at n = 3000, 0.03 s at n = 1000 with four jobs sharing a laptop; estimated below at 0.06 / 0.03).
            # sim_tractor.R works in whole blocks of 4000 variants (while (done < nv)), so nv is in effect rounded UP to a
            # multiple of 4000: 60 000 and 40 000 are exact; the quick cell runs 8000 and the smoke cell one block, 4000.
            g <- expand.grid(model = "LAT3", n = c(1000, 3000), ev = c(0.18, 0.10, 0.05), base_maf = c(0.01, 0.05), shard = 1:6,
                             stringsAsFactors = FALSE)
            g$nv <- ifelse(g$n == 1000, 60000, 40000); g$n_refit_all <- 250; g$reps <- 1
            if (quick) { g <- g[g$n == 1000 & g$ev == 0.10 & g$base_maf == 0.05 & g$shard == 1, ]; g$nv <- 8000; g$n_refit_all <- 50 }
            g
        },
        C = {
            g <- expand.grid(model = "LAT3", n = 3000, ev = c(0.30, 0.18, 0.10), ph = c("PH", "early", "late"), stringsAsFactors = FALSE)
            # the spec: HR 1.5 throughout under PH; HR 2.0 in one half of follow-up (and 1.0 in the other) when it is not
            g$maf <- "S1"; g$eff <- "focal"; g$hr <- ifelse(g$ph == "PH", 1.5, 2.0); g$reps <- 300
            if (quick) { g <- g[g$ev == 0.18, ]; g$reps <- 30 }
            g
        },
        D = {
            eff <- data.frame(eff = c("focal", "focal", "equal"), hr = c(1.5, 2.0, 1.5))
            g <- merge(expand.grid(model = "MIXED", n = 2400, ev = c(0.18, 0.10), stringsAsFactors = FALSE), eff)
            g$maf <- "S1"; g$reps <- 300
            if (quick) { g <- g[g$hr == 2.0 | g$eff == "equal", ]; g <- g[g$ev == 0.10, ]; g$reps <- 30 }
            g
        },
        E = {
            g <- expand.grid(model = c("LAT3", "CAR3"), n = c(500, 1000, 2000, 4000), ev = c(0.05, 0.10, 0.18, 0.30),
                             hr = c(1.2, 1.5, 2.0, 3.0), maf = MAF_SCEN$maf, eff = c("focal", "equal"), stringsAsFactors = FALSE)
            g$reps <- 200
            if (quick) { g <- g[g$model == "LAT3" & g$n %in% c(500, 2000) & g$ev %in% c(0.10, 0.30) & g$hr %in% c(1.5, 2.0) &
                                g$maf == "S1" & g$eff == "focal", ]; g$reps <- 20 }
            g
        },
        F = {
            g <- expand.grid(model = "LAT3", n = c(500, 1000, 2000), h2 = c(0.002, 0.005, 0.01, 0.02), maf = MAF_SCEN$maf,
                             eff = c("focal", "equal"), stringsAsFactors = FALSE)
            g$reps <- 200
            if (quick) { g <- g[g$n == 1000 & g$h2 %in% c(0.005, 0.02) & g$maf == "S1" & g$eff == "focal", ]; g$reps <- 20 }
            g
        },
        stop("unknown family '", fam, "' (A, B, C, D, E or F)"))
    g <- as.data.frame(g, stringsAsFactors = FALSE)
    # (smoke B: nv 1500 asks for less than one block, so sim_tractor.R runs one whole block of 4000 variants)
    if (SMOKE) { if (fam == "B") { g$nv <- 1500; g$n_refit_all <- 10 } else g$reps <- 3 }
    # every column every family may use, so the manifest has one shape
    for (col in c("model", "maf", "eff", "ph")) if (is.null(g[[col]])) g[[col]] <- NA_character_
    for (col in c("n", "ev", "hr", "h2", "base_maf", "shard", "nv", "n_refit_all")) if (is.null(g[[col]])) g[[col]] <- NA_real_
    g <- g[do.call(order, g[c("model", "n", "ev", "hr", "h2", "maf", "eff", "ph", "base_maf", "shard")]), , drop = FALSE]
    g$family <- fam; g$cell_id <- seq_len(nrow(g))
    # (B: the variants sim_tractor.R really runs, nv rounded up to whole blocks of 4000)
    g$est_sec <- if (fam == "B") round(ceiling(g$nv / 4000) * 4000 * ifelse(g$n == 1000, 0.03, 0.06)) else round(g$reps * sec_per_rep(fam, g$n))
    g[c("family", "cell_id", "reps", "est_sec", "model", "n", "ev", "hr", "h2", "maf", "eff", "ph", "base_maf", "shard", "nv", "n_refit_all")]
}

if (flag("--list-cells")) {
    m <- do.call(rbind, lapply(families, grid_family, quick = QUICK))
    write.table(m, stdout(), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    quit(status = 0)
}

# ---------------------------------------------------------------------------
# 2. One cell: its parameters
# ---------------------------------------------------------------------------
if (is.null(FAMILY) || is.na(CELL_ID) || is.null(OUT)) stop("give --family, --cell-id and --out (or --list-cells)")
cell <- grid_family(FAMILY, QUICK)
if (CELL_ID < 1 || CELL_ID > nrow(cell)) stop("family ", FAMILY, " has cells 1..", nrow(cell), "; got --cell-id ", CELL_ID)
cell <- as.list(cell[CELL_ID, ])
est_per_rep <- cell$est_sec / max(1, cell$reps)
if (!is.na(REPS_ARG)) cell$reps <- REPS_ARG
out_dir <- file.path(OUT, "cells", FAMILY); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- file.path(out_dir, sprintf("%s_%04d.rds", FAMILY, CELL_ID))
# Write the cell's output under a temporary name first, then rename it: a rename is all-or-nothing, so a task killed
# by its time limit in the middle of writing leaves no half-written <cell>.rds behind (which the submitter's "is this
# cell done?" check and the summary would otherwise take for a finished cell). The process id keeps two tasks apart.
save_atomic <- function(obj, path) {
    tmp <- sprintf("%s.tmp%d", path, Sys.getpid())
    saveRDS(obj, tmp)
    if (!file.rename(tmp, path)) stop("could not rename ", tmp, " to ", path)
    invisible(path)
}
seed <- SEED0 + match(FAMILY, LETTERS) * 100000L + CELL_ID * 101L
cat(sprintf("[cell] family %s cell %d: %s | reps %d | seed %d | BLAS threads: OPENBLAS_NUM_THREADS=%s OMP_NUM_THREADS=%s\n", FAMILY, CELL_ID,
            paste(names(cell), unlist(cell), sep = "=", collapse = " "), cell$reps, seed,
            Sys.getenv("OPENBLAS_NUM_THREADS", "(unset)"), Sys.getenv("OMP_NUM_THREADS", "(unset)")))
t_start <- Sys.time()

# Family B is the existing null simulation, run as it is (its own output format; summarised by summarise_tte_grid.R)
if (FAMILY == "B") {
    tmp <- sprintf("%s.tractor%d.rds", out_file, Sys.getpid())
    args <- c(file.path(SIM_DIR, "sim_tractor.R"), "survival", cell$n, cell$ev, cell$base_maf, cell$nv, tmp, seed, cell$n_refit_all)
    cat("[cell] Rscript", args, "\n")
    st <- system2(file.path(R.home("bin"), "Rscript"), args)       # its stdout / stderr go to this job's log, unfiltered
    if (st != 0 || !file.exists(tmp)) stop("sim_tractor.R exited with status ", st, " (its messages are just above)")
    r <- readRDS(tmp); r$cell <- cell; r$family <- "B"; r$quick <- QUICK; r$smoke <- SMOKE; r$secs_cell <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
    save_atomic(r, out_file); file.remove(tmp)
    cat(sprintf("[cell] done in %.0f s -> %s\n", r$secs_cell, out_file))
    quit(status = 0)
}

source(file.path(SIM_DIR, "sim_common.R"))         # censor_for_rate(), and bin/tractor_model.R (the pipeline's statistics)
set.seed(seed)

# ---------------------------------------------------------------------------
# 3. The data-generating model
# ---------------------------------------------------------------------------
# Global ancestry: Dirichlet, drawn as normalised gamma variables. Ancestry order EUR, AFR, AMR (as sim_tractor.R);
# EUR is the reference background (the pipeline's REF), so the local-ancestry columns are LA_AFR and LA_AMR.
MODELS <- list(LAT3 = c(EUR = 4.5, AFR = 1, AMR = 4.5), CAR3 = c(EUR = 4.5, AFR = 4.5, AMR = 1), AFAM2 = c(EUR = 2, AFR = 8))
focal_of <- function(model) if (model %in% c("LAT3", "MIXED")) "AMR" else "AFR"
REF <- "EUR"

draw_global <- function(n, alpha) { g <- sapply(alpha, function(a) rgamma(n, a)); g <- matrix(g, n); g <- g / rowSums(g); colnames(g) <- names(alpha); g }

# Per-ancestry ALT frequencies from the MAF scenario
anc_freq <- function(ancestries, focal, maf) {
    s <- MAF_SCEN[MAF_SCEN$maf == maf, ]
    q <- setNames(rep(s$q_third, length(ancestries)), ancestries)
    q[REF] <- s$q_eur; q[focal] <- s$q_focal
    q
}

# Genotypes of one causal SNP. Each haplotype's local ancestry is drawn from its person's global proportions
# (as sim_tractor.R); its allele from that ancestry's frequency. dose_a = ALT alleles on background a,
# hap_a = haplotypes of background a (0, 1, 2).
draw_geno <- function(gp, q) {
    n <- nrow(gp); K <- ncol(gp); anc <- colnames(gp)
    cum <- matrix(t(apply(gp, 1, cumsum)), n)          # each person's cumulative proportions
    pick <- function() { u <- runif(n); 1L + rowSums(u > cum[, -K, drop = FALSE]) }
    a1 <- pick(); a2 <- pick()
    al1 <- rbinom(n, 1, q[a1]); al2 <- rbinom(n, 1, q[a2])
    hap <- lapply(setNames(seq_len(K), anc), function(k) (a1 == k) + (a2 == k))
    dose <- lapply(setNames(seq_len(K), anc), function(k) al1 * (a1 == k) + al2 * (a2 == k))
    list(hap = hap, dose = dose)
}

# Non-genetic part of the log hazard (the same effects as sim_tractor.R): log HR 1.0 per unit of global AMR
# ancestry, 0.3 per SD of x2. The null model adjusts for the non-EUR global proportions and x2.
covariates <- function(gp) {
    X <- cbind(gp[, setdiff(colnames(gp), REF), drop = FALSE], x2 = rnorm(nrow(gp)))
    colnames(X) <- tolower(colnames(X)); X
}
lp_nongen <- function(gp, X) (if ("AMR" %in% colnames(gp)) 1.0 * gp[, "AMR"] else 0) + 0.3 * X[, "x2"]

# Planted per-background log HRs (or quantitative betas): focal only, equal on every background, or opposite
# (focal +log HR, EUR -log HR, any third background 0)
true_beta <- function(ancestries, focal, eff, b) {
    beta <- setNames(rep(0, length(ancestries)), ancestries)
    if (eff == "focal") beta[focal] <- b
    if (eff == "equal") beta[] <- b
    if (eff == "opposite") { beta[focal] <- b; beta[REF] <- -b }
    beta
}

# Weibull baseline, shape 1.2: cumulative baseline hazard Lambda0(t) = lam t^k, so T = Lambda0^-1(E / exp(lp)),
# E ~ Exp(1). ph = "early": the genetic HR acts before t* (the median event time) and is 1 after; "late": the reverse
# (simulated by inverting the piecewise cumulative hazard).
WB_K <- 1.2; WB_LAM <- 0.1
L0inv <- function(x) (x / WB_LAM)^(1 / WB_K)
L0 <- function(t) WB_LAM * t^WB_K
draw_time <- function(E, lp0, lg, ph = "PH", tstar = NA) {
    if (ph == "PH") return(L0inv(E / exp(lp0 + lg)))
    e1 <- exp(lp0 + if (ph == "early") lg else 0); e2 <- exp(lp0 + if (ph == "early") 0 else lg)
    Ls <- L0(tstar); before <- E < Ls * e1
    ifelse(before, L0inv(E / e1), L0inv(Ls + (E - Ls * e1) / e2))
}
# uniform censoring on (0, c) with c tuned to the target event fraction (censor_for_rate of sim_common.R); times then
# put on a whole-day scale (median follow-up 1000 "days", rounded up) so that ties occur as in real EFS / OS data and
# the Breslow handling of ties is exercised. A monotone rescaling: it changes nothing else in a Cox model.
censor <- function(t_ev, er) {
    u <- runif(length(t_ev)); cmax <- censor_for_rate(t_ev, er, u)
    time <- pmin(t_ev, cmax * u); event <- as.integer(t_ev <= cmax * u)
    list(time = ceiling(time * 1000 / median(time)), event = event, raw = time)
}

# ---------------------------------------------------------------------------
# 4. The analyses of one replicate
# ---------------------------------------------------------------------------
MAC_MIN <- 10            # the pipeline's --mac_min default
REFIT_P <- 1e-4          # the pipeline's --joint_refit_p default

# The pipeline's survival null: coxph (Breslow) on the covariates, then cox_ops() for P y and D'PD, the
# retrospective SPA, and the refit data that P_JOINT's refit uses
null_surv <- function(time, event, X) {
    fit <- coxph(Surv(time, event) ~ X, ties = "breslow")
    ops <- cox_ops(time, event, as.numeric(fit$linear.predictors), X)
    spa <- spa_prepare("retrospective", resid = ops$PY, cutoff = 2)
    rd <- list(type = "cox", time = time, event = event, strata = NULL, X = X)
    list(ops = ops, opts = test_opts(spa = spa, refit = rd, refit_p = REFIT_P, events = event))
}
# The pipeline's quantitative null without a GRM: GENESIS's linear null reduces to P = (I - H) / sigma^2, so
# P y = residuals / sigma^2 and D'PD = (residualised D)'(residualised D) / sigma^2; no SPA (spa method none) and
# no refit (P_JOINT is the score test), as the adapter does for a quantitative trait
null_lin <- function(y, X) {
    X1 <- cbind(1, X); Q <- qr(X1); r <- qr.resid(Q, y); s2 <- sum(r^2) / (length(y) - ncol(X1))
    ops <- list(type = "linear", PY = r / s2, proj_crossprod = function(D) crossprod(qr.resid(Q, as.matrix(D))) / s2)
    list(ops = ops, opts = test_opts(spa = NULL, refit = NULL, refit_p = REFIT_P, events = NULL))
}

# The pipeline's Tractor test of the causal SNP, unpacked into named numbers
run_tractor <- function(g, nul, ancestries, prefix = "") {
    non_ref <- setdiff(ancestries, REF)
    r <- test_variant_tractor(g$hap[non_ref], g$dose[ancestries], g$hap[ancestries], nul$ops, ancestries, REF, MAC_MIN, nul$opts)
    o <- c(tot_b1 = r$total$beta %||% NA, tot_se1 = r$total$se %||% NA, p_tot = r$total$p %||% NA, p_tot_norm = r$total$p_normal %||% NA,
           p_joint_score = r$joint$p_score %||% NA, p_joint = r$joint$p %||% NA, p_acat = r$joint$p_acat %||% NA,
           joint_refit = as.numeric(isTRUE(grepl("lrt", r$joint$method) && !grepl("^score", r$joint$method))),
           q_het1 = r$het$Q %||% NA, p_het1 = r$het$p %||% NA, tractor_ok = as.numeric(r$status == "ok"))
    for (a in ancestries) {
        m <- r$marginal[[a]]
        o[paste0(c("b1_", "se1_", "p_", "pn_", "sep_", "mac_"), a)] <-
            c(m$beta, m$se, m$p, m$p_normal, se_from_p(m$beta, m$p, m$se), r$mac[[a]])
    }
    if (prefix != "") names(o) <- paste0(prefix, names(o))
    o
}

# The EXACT refit: coxph(Surv ~ covariates + LA_<non-ref> + Dose_<each background tested>) (or lm for MRD): BETA,
# SE, 95 % CI per background, the joint likelihood-ratio test of all dose terms (vs covariates + LA), the Wald
# heterogeneity Q (BETA_a - BETA_first, full covariance), and (survival, zph = TRUE) cox.zph per dose term and global.
# The dose terms are those the pipeline tests (background MAC >= MAC_MIN and the dose varies).
# firth = TRUE (family A): also the Firth-penalized Cox fit of the same model, with the pipeline's own cox_fit_firth()
# (bin/tractor_model.R; the fit the pipeline's joint refit switches to when a background has fewer than 10 carrier
# events). Its estimate exists even when the ordinary ML estimate is infinite (no events among a background's
# carriers). bf_<anc> / sef_<anc>: its BETA and Wald SE (from the information at the Firth estimate, as coxphf
# reports it); firth_conv: 1 if its Newton iterations converged.
run_exact <- function(y, X, g, ancestries, survival = TRUE, zph = FALSE, prefix = "", firth = FALSE) {
    non_ref <- setdiff(ancestries, REF)
    mac <- sapply(ancestries, function(a) mac_minor(sum(g$dose[[a]]), sum(g$hap[[a]])))
    tested <- ancestries[mac >= MAC_MIN & sapply(ancestries, function(a) var(g$dose[[a]]) > 0)]
    o <- c(setNames(rep(NA_real_, 5 * length(ancestries)), c(t(outer(c("bx_", "sex_", "pw_", "zph_", "inx_"), ancestries, paste0)))),
           p_lrt = NA, q_hetx = NA, p_hetx = NA, zph_global = NA, exact_ok = 0, exact_warn = 0)
    if (firth) o <- c(o, setNames(rep(NA_real_, 2 * length(ancestries)), c(t(outer(c("bf_", "sef_"), ancestries, paste0)))), firth_conv = NA)
    o[paste0("inx_", ancestries)] <- as.numeric(ancestries %in% tested)
    if (length(tested) == 0) return(if (prefix != "") setNames(o, paste0(prefix, names(o))) else o)
    LA <- sapply(non_ref, function(a) g$hap[[a]]); LA <- matrix(LA, nrow(X)); colnames(LA) <- paste0("LA_", non_ref)
    LA <- LA[, apply(LA, 2, var) > 0, drop = FALSE]
    G <- sapply(tested, function(a) g$dose[[a]]); G <- matrix(G, nrow(X)); colnames(G) <- paste0("Dose_", tested)
    d <- data.frame(X, LA, G, check.names = FALSE)
    warn <- 0
    fitf <- function(cols) withCallingHandlers(
        if (survival) coxph(as.formula(paste("Surv(y$time, y$event) ~", paste(sprintf("`%s`", cols), collapse = " + "))), data = d, ties = "breslow")
        else lm(as.formula(paste("y ~", paste(sprintf("`%s`", cols), collapse = " + "))), data = d),
        warning = function(w) { warn <<- warn + 1; invokeRestart("muffleWarning") })
    res <- tryCatch({
        f1 <- fitf(colnames(d)); f0 <- fitf(c(colnames(X), colnames(LA)))
        b <- coef(f1)[colnames(G)]; V <- vcov(f1)[colnames(G), colnames(G), drop = FALSE]
        if (anyNA(b)) stop("a dose coefficient is NA (collinear)")
        o[paste0("bx_", tested)] <- b; o[paste0("sex_", tested)] <- sqrt(diag(V))
        o[paste0("pw_", tested)] <- 2 * pnorm(-abs(b / sqrt(diag(V))))
        o["p_lrt"] <- if (survival) pchisq(2 * (f1$loglik[2] - f0$loglik[2]), length(tested), lower.tail = FALSE)
                      else anova(f0, f1)[2, "Pr(>F)"]
        if (length(tested) >= 2) {
            C <- cbind(-1, diag(length(tested) - 1)); Cb <- C %*% b
            o["q_hetx"] <- as.numeric(t(Cb) %*% solve(C %*% V %*% t(C)) %*% Cb)
            o["p_hetx"] <- pchisq(o[["q_hetx"]], length(tested) - 1, lower.tail = FALSE)
        }
        if (survival && zph) {
            z <- cox.zph(f1, transform = "km", terms = TRUE)$table
            o[paste0("zph_", tested)] <- z[paste0("Dose_", tested), "p"]; o["zph_global"] <- z["GLOBAL", "p"]
        }
        o["exact_ok"] <- 1
        o
    }, error = function(e) { cat("[rep] exact refit failed:", conditionMessage(e), "\n"); o })
    res["exact_warn"] <- warn
    if (firth && survival) {
        # the same design as the ML fit (covariates, LA, doses), penalized; tryCatch so a failure leaves NA, not a lost replicate
        res <- tryCatch({
            A <- as.matrix(d); ff <- cox_fit_firth(y$time, y$event, A, firth = TRUE)
            info <- .cox_eval(ff$beta, A, .cox_parts(y$time, y$event, NULL), firth = FALSE)$info
            Vf <- tryCatch(solve(info), error = function(e) ginv_sym(info))
            j <- match(colnames(G), colnames(A))
            res[paste0("bf_", tested)] <- ff$beta[j]; res[paste0("sef_", tested)] <- sqrt(diag(Vf)[j])
            res["firth_conv"] <- as.numeric(ff$converged)
            res
        }, error = function(e) { cat("[rep] Firth fit failed:", conditionMessage(e), "\n"); res })
    }
    if (prefix != "") names(res) <- paste0(prefix, names(res))
    res
}
# The exact total-dose test (the standard GWAS model): coxph / lm on covariates + the total dose, Wald
run_exact_total <- function(y, X, G, survival = TRUE, prefix = "") {
    o <- c(tot_bx = NA, tot_sex = NA, p_tot_wald = NA)
    o <- tryCatch(suppressWarnings({
        f <- if (survival) coxph(Surv(y$time, y$event) ~ X + G, ties = "breslow") else lm(y ~ X + G)
        b <- coef(f)[["G"]]; s <- sqrt(vcov(f)["G", "G"]); c(tot_bx = b, tot_sex = s, p_tot_wald = 2 * pnorm(-abs(b / s)))
    }), error = function(e) o)
    if (prefix != "") names(o) <- paste0(prefix, names(o))
    o
}

# ---------------------------------------------------------------------------
# 5. One replicate of families A, C, E, F (one admixed cohort)
# ---------------------------------------------------------------------------
one_rep_admixed <- function(cell) {
    alpha <- MODELS[[cell$model]]; ancestries <- names(alpha); focal <- focal_of(cell$model)
    gp <- draw_global(cell$n, alpha); X <- covariates(gp)
    q <- anc_freq(ancestries, focal, cell$maf); g <- draw_geno(gp, q)
    G <- Reduce(`+`, g$dose[ancestries])
    D <- sapply(ancestries, function(a) g$dose[[a]]); D <- matrix(D, cell$n); colnames(D) <- ancestries
    if (FAMILY == "F") {
        # MRD block: y = non-genetic part + sum_a beta_a Dose_a + e, e ~ N(0, 1). beta is scaled so the SNP explains
        # h2 of the variance of y in this sample: b^2 var(g) / (b^2 var(g) + var(non-genetic) + 1) = h2
        w <- true_beta(ancestries, focal, cell$eff, 1)
        gw <- as.numeric(D %*% w); nong <- lp_nongen(gp, X)
        b <- if (var(gw) > 0) sqrt(cell$h2 * (var(nong) + 1) / ((1 - cell$h2) * var(gw))) else 0
        beta <- w * b
        y <- nong + as.numeric(D %*% beta) + rnorm(cell$n)
        nul <- null_lin(y, X)
        o <- c(run_tractor(g, nul, ancestries), run_exact_total(y, X, G, survival = FALSE), run_exact(y, X, g, ancestries, survival = FALSE))
        # MRD is reported in 4 log levels with fixed clinical cut points, most patients in the lowest: the same outcome
        # cut into 4 ordered levels at the quantiles that give the shares MRD_LEVEL_PROPS (section 1), analysed as a
        # quantitative 0-3 score (the pipeline's mrd_level is 1-4 as a linear trend: the same test, shifted by 1)
        y4 <- as.numeric(cut(y, quantile(y, c(0, cumsum(MRD_LEVEL_PROPS))), include.lowest = TRUE)) - 1
        nul4 <- null_lin(y4, X)
        o <- c(o, run_tractor(g, nul4, ancestries, prefix = "l4_"), run_exact(y4, X, g, ancestries, survival = FALSE, prefix = "l4_"))
        o <- c(o, setNames(beta, paste0("true_", ancestries)), events = NA, var_G = var(G), freq_G = mean(G) / 2)
        return(o)
    }
    beta <- true_beta(ancestries, focal, cell$eff, log(cell$hr))
    lp0 <- lp_nongen(gp, X); lg <- as.numeric(D %*% beta); E <- rexp(cell$n)
    ph <- if (is.na(cell$ph)) "PH" else cell$ph; tstar <- NA
    if (ph != "PH") {
        # t* = the median observed event time of the same cohort WITHOUT the genetic effect, at the same event fraction:
        # about half the events fall before it
        c0 <- censor(draw_time(E, lp0, 0), cell$ev); tstar <- median(c0$raw[c0$event == 1])
    }
    y <- censor(draw_time(E, lp0, lg, ph, tstar), cell$ev)
    nul <- null_surv(y$time, y$event, X)
    o <- c(run_tractor(g, nul, ancestries), run_exact_total(y, X, G),
           run_exact(y, X, g, ancestries, survival = TRUE, zph = FAMILY %in% c("A", "C"), firth = FAMILY == "A"))
    # var_Gres: the variance of the total dose left after regressing it on the covariates the Cox model adjusts for
    # (global ancestry, x2), i.e. var(G) (1 - R^2); the Hsieh-Lavori power formula for an adjusted model uses it
    c(o, setNames(beta, paste0("true_", ancestries)), events = sum(y$event), var_G = var(G), freq_G = mean(G) / 2,
      var_Gres = var(qr.resid(qr(cbind(1, X)), G)))
}

# ---------------------------------------------------------------------------
# 6. One replicate of family D: admixed LAT3 (1500) + homogeneous AFR, EUR, AMR (300 each)
# ---------------------------------------------------------------------------
GROUPS_D <- c(ADMIXED = 1500, AFR = 300, EUR = 300, AMR = 300)
one_rep_mixed <- function(cell) {
    ancestries <- c("EUR", "AFR", "AMR"); focal <- "AMR"
    sizes <- GROUPS_D; if (QUICK) sizes <- sizes            # same sizes in quick mode (fewer reps only)
    grp <- rep(names(sizes), sizes); n <- length(grp)
    gp <- matrix(0, n, 3, dimnames = list(NULL, ancestries))
    adm <- grp == "ADMIXED"; gp[adm, ] <- draw_global(sum(adm), MODELS$LAT3)[, ancestries]
    for (a in ancestries) gp[grp == a, a] <- 1           # homogeneous people: all local ancestry = their group
    X <- covariates(gp)                                   # amr, afr (global), x2
    q <- anc_freq(ancestries, focal, cell$maf); g <- draw_geno(gp, q)
    D <- sapply(ancestries, function(a) g$dose[[a]]); G <- rowSums(D)
    beta <- true_beta(ancestries, focal, cell$eff, log(cell$hr))
    y <- censor(draw_time(rexp(n), lp_nongen(gp, X), as.numeric(D %*% beta)), cell$ev)
    o <- c(events = sum(y$event), setNames(beta, paste0("true_", ancestries)))
    sub <- function(idx) list(hap = lapply(g$hap, `[`, idx), dose = lapply(g$dose, `[`, idx))
    # (1) stratified: each group alone, the standard total-dose model (its own covariates: global proportions and x2 in
    # the admixed group, x2 alone in a homogeneous one); P_TOTAL with the SPA, and the exact coxph BETA / SE for the meta
    st <- list()
    for (s in names(sizes)) {
        idx <- which(grp == s); Xs <- if (s == "ADMIXED") X[idx, , drop = FALSE] else X[idx, "x2", drop = FALSE]
        ys <- list(time = y$time[idx], event = y$event[idx])
        mac_s <- mac_minor(sum(G[idx]), 2 * length(idx))
        if (mac_s < MAC_MIN || sum(ys$event) < 2) { st[[s]] <- c(b = NA, se = NA, p = NA, b1 = NA, sep = NA); next }
        nul <- null_surv(ys$time, ys$event, Xs)
        nul$opts$assoc_model <- "standard"
        tr <- run_tractor(sub(idx), nul, ancestries)
        ex <- run_exact_total(ys, Xs, G[idx])
        st[[s]] <- c(b = ex[["tot_bx"]], se = ex[["tot_sex"]], p = tr[["p_tot"]], b1 = tr[["tot_b1"]],
                     sep = se_from_p(tr[["tot_b1"]], tr[["p_tot"]], tr[["tot_se1"]]))
        if (s == "ADMIXED") {
            # (2) Tractor on the admixed group alone (the same null), and its exact refit
            nul$opts$assoc_model <- "tractor"
            o <- c(o, run_tractor(sub(idx), nul, ancestries, prefix = "adm_"),
                   run_exact(ys, Xs, sub(idx), ancestries, survival = TRUE, prefix = "adm_"))
        }
    }
    S <- do.call(rbind, st)
    for (s in rownames(S)) o[paste0("st_", s, "_", c("b", "se", "p"))] <- S[s, c("b", "se", "p")]
    ivw <- function(b, se) { ok <- !is.na(b) & !is.na(se) & se > 0; if (!any(ok)) return(c(NA, NA, NA))
        w <- 1 / se[ok]^2; bb <- sum(w * b[ok]) / sum(w); ss <- sqrt(1 / sum(w)); c(bb, ss, 2 * pnorm(-abs(bb / ss))) }
    o[c("meta_b", "meta_se", "p_meta")] <- ivw(S[, "b"], S[, "se"])           # exact coxph per group
    o[c("meta1_b", "meta1_se", "p_meta1")] <- ivw(S[, "b1"], S[, "sep"])      # one-step BETA with the p-consistent SE (as the pipeline's pooled file)
    # (3) everyone pooled, with group indicators in the null: Tractor and (4) the standard total-dose test from the same call
    Xp <- cbind(X, grp_afr = as.numeric(grp == "AFR"), grp_eur = as.numeric(grp == "EUR"), grp_amr = as.numeric(grp == "AMR"))
    nul <- null_surv(y$time, y$event, Xp)
    o <- c(o, run_tractor(g, nul, ancestries, prefix = "pool_"), run_exact(y, Xp, g, ancestries, survival = TRUE, prefix = "pool_"))
    o
}

# ---------------------------------------------------------------------------
# 7. Run the replicates; write the cell
# ---------------------------------------------------------------------------
rows <- vector("list", cell$reps); t_rep <- numeric(cell$reps)
for (r in seq_len(cell$reps)) {
    t0 <- Sys.time()
    rows[[r]] <- tryCatch(if (FAMILY == "D") one_rep_mixed(cell) else one_rep_admixed(cell),
                          error = function(e) { cat(sprintf("[rep %d] FAILED: %s\n", r, conditionMessage(e))); NULL })
    t_rep[r] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    if (r %% max(1, cell$reps %/% 5) == 0) cat(sprintf("[cell] rep %d / %d, %.2f s per rep so far\n", r, cell$reps, mean(t_rep[1:r])))
}
ok <- !vapply(rows, is.null, NA)
cols <- unique(unlist(lapply(rows[ok], names)))
res <- as.data.frame(do.call(rbind, lapply(rows[ok], function(v) { v <- v[cols]; names(v) <- cols; v })))
res$rep <- which(ok)
secs <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
save_atomic(list(family = FAMILY, cell = cell, seed = seed, quick = QUICK, smoke = SMOKE, reps = res, n_failed = sum(!ok),
                 secs_cell = secs, sec_per_rep = mean(t_rep), mrd_level_props = if (FAMILY == "F") MRD_LEVEL_PROPS), out_file)
cat(sprintf("[cell] done: %d reps (%d failed) in %.1f s (%.3f s per rep; the grid assumed %.3f) -> %s\n",
            sum(ok), sum(!ok), secs, mean(t_rep), est_per_rep, out_file))
if (sum(!ok) > 0.1 * cell$reps) { cat("[cell] ERROR: more than 10 % of the replicates failed\n"); quit(status = 1) }
