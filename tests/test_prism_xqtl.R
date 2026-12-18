#!/usr/bin/env Rscript
# Unit checks for bin/run_prism_xqtl.R (the PRISM-xQTL reimplementation) on simulated summary statistics.
#   Rscript tests/test_prism_xqtl.R <repo>
# Prints "ok"/"FAIL"/"SKIP" per check and exits 1 if any check failed. The coloc checks need the hyprcoloc
# package. When it is missing, the test tries to install it from GitHub (jrs95/hyprcoloc, pinned commit) into
# a temporary library, and reports SKIP only if that fails. The mr and mediation steps need only data.table.
args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) > 0) args[1] else ".")
script <- file.path(repo, "bin", "run_prism_xqtl.R")
suppressPackageStartupMessages(library(data.table))

failed <- 0L; passed <- 0L; skipped <- 0L
check <- function(what, cond) {
    if (isTRUE(cond)) { cat("ok   ", what, "\n"); passed <<- passed + 1L } else { cat("FAIL ", what, "\n"); failed <<- failed + 1L }
}
skip <- function(what, why) { cat("SKIP ", what, " (", why, ")\n", sep = ""); skipped <<- skipped + 1L }
rscript <- file.path(R.home("bin"), "Rscript")
run <- function(argv, env = character()) {
    out <- suppressWarnings(system2(rscript, c(script, argv), stdout = TRUE, stderr = TRUE, env = env))
    st <- attr(out, "status"); if (is.null(st)) st <- 0L
    r <- list(status = st, text = paste(out, collapse = "\n"))
    if (st != 0) cat("---- run output ----\n", r$text, "\n--------------------\n")
    r
}
d <- Sys.getenv("PRISM_TEST_DIR", tempfile("prism_test_")); dir.create(d, showWarnings = FALSE)
set.seed(41611629)

# ---- steps that are not implemented fail closed ---------------------------------------------------
for (s in c("pleiotropy", "annotate")) {
    o <- file.path(d, s)
    r <- suppressWarnings(system2(rscript, c(script, s, "--out", o), stdout = TRUE, stderr = TRUE))
    st <- attr(r, "status"); if (is.null(st)) st <- 0L
    check(paste0(s, ": exits 1 and says it is not available"), st == 1L && any(grepl("not available", r)))
    check(paste0(s, ": writes nothing"), !length(list.files(d, pattern = paste0("^", s))))
}

# ---- simulated locus ------------------------------------------------------------------------------
m <- 400; pos <- 1e6 + seq_len(m) * 1000
snp <- sprintf("rs%d", seq_len(m)); lead <- snp[200]
gb <- rnorm(m, 0, 0.01); gse <- rep(0.01, m) * runif(m, 0.9, 1.1); gb[200] <- 0.09
gwas <- data.table(SNP = snp, CHR = 1L, POS = pos, BETA = gb, SE = gse, P = 2 * pnorm(-abs(gb / gse)), N = 20000)
mkq <- function(gene, causal, eff, idx = seq_len(m)) {
    b <- rnorm(length(idx), 0, 0.02); se <- rep(0.02, length(idx))
    if (!is.na(causal)) b[idx == causal] <- eff
    data.table(SNP = snp[idx], CHR = 1L, POS = pos[idx], DATASET = "eQTL_blood", GENE = gene, BETA = b, SE = se,
               P = 2 * pnorm(-abs(b / se)), N = 500)
}
qtl <- rbind(mkq("SHARED", 200, 0.25), mkq("ELSEWHERE", 320, 0.25), mkq("TINY", 200, 0.25, idx = 198:202))
gf <- file.path(d, "gwas.tsv"); qf <- file.path(d, "qtl.tsv"); lf <- file.path(d, "leads.tsv")
fwrite(gwas, gf, sep = "\t"); fwrite(qtl, qf, sep = "\t"); fwrite(data.table(SNP = c(lead, "rs_absent")), lf, sep = "\t")
cargs <- c("coloc", "--gwas", gf, "--qtl", qf, "--leads", lf, "--gwas-binary", "no")

# fail closed without hyprcoloc: the child runs with R_LIBS pointing at an empty library. That hides a
# hyprcoloc installed through R_LIBS, not one in R's default library; then this check is skipped.
empty <- file.path(d, "emptylib"); dir.create(empty, showWarnings = FALSE)
o <- file.path(d, "nohc")
r <- suppressWarnings(system2(rscript, c(script, cargs, "--out", o), stdout = TRUE, stderr = TRUE, env = paste0("R_LIBS=", empty)))
st <- attr(r, "status"); if (is.null(st)) st <- 0L
if (st == 0L) skip("coloc: fail closed without hyprcoloc", "hyprcoloc is in R's default library, so it cannot be hidden") else
    check("coloc: without hyprcoloc exits 1, names the package, writes no table",
          st == 1L && any(grepl("hyprcoloc package is not installed", r)) && !file.exists(paste0(o, ".prism_coloc.tsv")))

have_hc <- requireNamespace("hyprcoloc", quietly = TRUE)
if (!have_hc) {
    lib <- Sys.getenv("PRISM_TEST_LIB", file.path(d, "rlib")); dir.create(lib, showWarnings = FALSE, recursive = TRUE)
    .libPaths(c(lib, .libPaths()))
    Sys.setenv(R_LIBS = paste(c(lib, Sys.getenv("R_LIBS")[nzchar(Sys.getenv("R_LIBS"))]), collapse = .Platform$path.sep))
    cat("hyprcoloc is not installed: trying to install it into", lib, "\n")
    msg <- tryCatch({
        if (!requireNamespace("remotes", quietly = TRUE)) stop("remotes is not installed")
        remotes::install_github("jrs95/hyprcoloc", ref = "0348bbdd977be731d82e4efda115a9bed63cd44f", lib = lib,
                                dependencies = FALSE, upgrade = "never", build_vignettes = FALSE); ""
    }, error = function(e) conditionMessage(e))
    have_hc <- requireNamespace("hyprcoloc", quietly = TRUE)
    cat(if (have_hc) "installed\n" else paste0("install failed: ", msg, "\n"))
}
if (!have_hc) {
    skip("coloc runs", "hyprcoloc is not installed and the install attempt above failed; see envs/gwas-r.yml")
} else {
    o <- file.path(d, "c")
    r <- run(c(cargs, "--out", o))
    check("coloc: exit 0", r$status == 0)
    res <- if (file.exists(paste0(o, ".prism_coloc.tsv"))) fread(paste0(o, ".prism_coloc.tsv")) else data.table()
    check("coloc: one row per lead x dataset x gene in the window (3)", nrow(res) == 3)
    sh <- res[GENE == "SHARED"]; el <- res[GENE == "ELSEWHERE"]; ti <- res[GENE == "TINY"]
    check("coloc: shared causal variant colocalizes (PPFC > 0.7) at the lead", nrow(sh) == 1 && isTRUE(sh$coloc) &&
          sh$ppfc > 0.7 && sh$candidate_snp == lead)
    check("coloc: a QTL with a different causal variant does not colocalize", nrow(el) == 1 && !isTRUE(el$coloc))
    check("coloc: fewer shared variants than --min-snps is not run, and says so", nrow(ti) == 1 && is.na(ti$ppfc) &&
          grepl("fewer than 10", ti$status))
    check("coloc: a lead missing from the GWAS is logged", grepl("rs_absent", paste(readLines(paste0(o, ".prism_coloc.log")), collapse = " ")))
    check("coloc: the PPFC equals a direct hyprcoloc call", {
        mm <- merge(gwas[, .(SNP, POS, gb = BETA, gs = SE)], qtl[GENE == "SHARED", .(SNP, qb = BETA, qs = SE)], by = "SNP")
        setorder(mm, POS)
        invisible(capture.output(h <- hyprcoloc::hyprcoloc(cbind(mm$gb, mm$qb), cbind(mm$gs, mm$qs), trait.names = c("GWAS", "x"),
                                                         snp.id = mm$SNP)))
        isTRUE(all.equal(as.numeric(h$results$posterior_prob[1]), sh$ppfc, tolerance = 1e-6))
    })
    o2 <- file.path(d, "c2")
    r <- run(c(cargs, "--out", o2, "--lead-qtl-p", "1e-6"))
    res2 <- if (file.exists(paste0(o2, ".prism_coloc.tsv"))) fread(paste0(o2, ".prism_coloc.tsv")) else data.table(GENE = character())
    check("coloc: --lead-qtl-p keeps only genes whose QTL is significant at the lead", r$status == 0 &&
          setequal(res2$GENE, c("SHARED", "TINY")))
    r <- suppressWarnings(system2(rscript, c(script, "coloc", "--gwas", gf, "--qtl", qf, "--leads", lf, "--out", file.path(d, "c3")),
                                  stdout = TRUE, stderr = TRUE))
    check("coloc: refused without --gwas-binary (no default)", identical(attr(r, "status"), 1L) && any(grepl("--gwas-binary", r)))
}

# ---- MR -------------------------------------------------------------------------------------------
# exposure: 4 strong instruments (rs1, rs10, rs20, rs30), rs2 in LD r = 0.9 with rs1 (clumped away),
# rs40 a weak exposure instrument with a strong outcome effect (removed by Steiger).
ids <- c("rs1", "rs2", "rs10", "rs20", "rs30", "rs40", "rs50")
bx <- c(0.30, 0.28, -0.25, 0.20, 0.35, 0.05, 0.001); sx <- rep(0.02, 7)
px <- 2 * pnorm(-abs(bx / sx)); px[6] <- 1e-6
ex <- data.table(SNP = ids, CHR = 1L, POS = c(1, 2, 10, 20, 30, 40, 50) * 1e5, DATASET = "eQTL_blood", GENE = "G1",
                 BETA = bx, SE = sx, P = px, N = 500)
by <- 0.5 * bx + c(0.004, 0, -0.006, 0.003, 0.002, 0.2, 0); sy <- rep(0.01, 7)
oc <- data.table(SNP = ids, BETA = by, SE = sy, P = 2 * pnorm(-abs(by / sy)), N = 20000)
L <- diag(7); dimnames(L) <- list(ids, ids); L["rs1", "rs2"] <- L["rs2", "rs1"] <- 0.9
ef <- file.path(d, "exp.tsv"); of <- file.path(d, "out.tsv"); ldf <- file.path(d, "ld.tsv")
fwrite(ex, ef, sep = "\t"); fwrite(oc, of, sep = "\t"); fwrite(as.data.table(L), ldf, sep = "\t")
o <- file.path(d, "mr")
r <- run(c("mr", "--exposure", ef, "--outcome", of, "--outcome-type", "quantitative", "--ld", ldf, "--out", o))
check("mr: exit 0", r$status == 0)
mr <- if (file.exists(paste0(o, ".prism_mr.tsv"))) fread(paste0(o, ".prism_mr.tsv")) else data.table()
check("mr: P < 5e-5 keeps 6 instruments, clumping removes rs2 (r2 0.81), Steiger removes rs40",
      nrow(mr) == 1 && mr$n_iv_p == 6 && mr$n_iv_clumped == 5 && mr$n_steiger_removed == 1 && mr$nsnp == 4)
keep <- c(1, 3, 4, 5)
w <- 1 / sy[keep]^2
b_ivw <- sum(w * bx[keep] * by[keep]) / sum(w * bx[keep]^2)
fit <- summary(lm(by[keep] ~ -1 + bx[keep], weights = w))
se_ivw <- fit$coef[1, 2] / min(1, fit$sigma)
check("mr: IVW estimate equals the weighted regression through the origin", nrow(mr) == 1 && mr$method == "Inverse variance weighted" &&
      abs(mr$BETA - b_ivw) < 1e-10 && abs(mr$SE - se_ivw) < 1e-10)
check("mr: IVW estimate recovers the simulated effect (0.5 +- 0.05)", nrow(mr) == 1 && abs(mr$BETA - 0.5) < 0.05)
check("mr: Cochran's Q = sigma^2 x (k - 1)", nrow(mr) == 1 && abs(mr$Q - fit$sigma^2 * 3) < 1e-8 && mr$Q_df == 3)
if (requireNamespace("TwoSampleMR", quietly = TRUE)) {
    t1 <- TwoSampleMR::mr_ivw(bx[keep], by[keep], sx[keep], sy[keep])
    check("mr: IVW equals TwoSampleMR::mr_ivw", abs(t1$b - mr$BETA) < 1e-10 && abs(t1$se - mr$SE) < 1e-10)
} else skip("mr: IVW equals TwoSampleMR::mr_ivw", "TwoSampleMR is not installed; checked against the closed form above")

# one instrument -> Wald ratio
ex1 <- ex[SNP %in% c("rs1", "rs50")]; ef1 <- file.path(d, "exp1.tsv"); fwrite(ex1, ef1, sep = "\t")
o <- file.path(d, "mr1")
r <- run(c("mr", "--exposure", ef1, "--outcome", of, "--outcome-type", "binary", "--ivs-preclumped", "--out", o))
mr1 <- if (file.exists(paste0(o, ".prism_mr.tsv"))) fread(paste0(o, ".prism_mr.tsv")) else data.table()
check("mr: one instrument uses the Wald ratio b_out/b_exp, se_out/|b_exp|", r$status == 0 && nrow(mr1) == 1 &&
      mr1$method == "Wald ratio" && abs(mr1$BETA - by[1] / bx[1]) < 1e-12 && abs(mr1$SE - sy[1] / abs(bx[1])) < 1e-12)
check("mr: binary outcome -> Steiger not run, and the table says why", nrow(mr1) == 1 && startsWith(mr1$steiger, "not_run") &&
      is.na(mr1$n_steiger_removed))
r <- suppressWarnings(system2(rscript, c(script, "mr", "--exposure", ef, "--outcome", of, "--outcome-type", "quantitative",
                                         "--out", file.path(d, "mr2")), stdout = TRUE, stderr = TRUE))
check("mr: refused without --ld or --ivs-preclumped", identical(attr(r, "status"), 1L) && any(grepl("independent", r)))
pf <- file.path(d, "pairs.tsv"); fwrite(data.table(DATASET = "eQTL_blood", GENE = c("G1", "G2"), coloc = c(FALSE, TRUE)), pf, sep = "\t")
o <- file.path(d, "mr3")
r <- run(c("mr", "--exposure", ef, "--outcome", of, "--outcome-type", "quantitative", "--ld", ldf, "--pairs", pf, "--out", o))
mr3 <- if (file.exists(paste0(o, ".prism_mr.tsv"))) fread(paste0(o, ".prism_mr.tsv")) else data.table(x = 1)
check("mr: --pairs with a coloc column keeps only colocalized exposures (none here)", r$status == 0 && nrow(mr3) == 0)

# ---- mediation ------------------------------------------------------------------------------------
mi <- data.table(mediation_id = c("m1", "m1", "m1", "m2", "m2"), step = c("b1", "b2", "b3", "b1", "b2"),
                 BETA = c(0.4, 0.5, 0.25, 0.3, -0.2), SE = c(0.05, 0.1, 0.05, 0.1, 0.05))
mf <- file.path(d, "med.tsv"); fwrite(mi, mf, sep = "\t")
o <- file.path(d, "med")
r <- run(c("mediation", "--input", mf, "--out", o))
md <- if (file.exists(paste0(o, ".prism_mediation.tsv"))) fread(paste0(o, ".prism_mediation.tsv")) else data.table(mediation_id = character())
m1 <- md[mediation_id == "m1"]; m2 <- md[mediation_id == "m2"]
sse <- sqrt(0.5^2 * 0.05^2 + 0.4^2 * 0.1^2)
check("mediation: indirect = b1*b2, Sobel SE and P, proportion = b1*b2/b3", r$status == 0 && nrow(m1) == 1 &&
      abs(m1$indirect - 0.2) < 1e-12 && abs(m1$sobel_se - sse) < 1e-12 &&
      abs(m1$sobel_p - 2 * pnorm(-0.2 / sse)) < 1e-12 && abs(m1$proportion_mediated - 0.8) < 1e-12)
check("mediation: without b3 there is no proportion, and the status says so", nrow(m2) == 1 && is.na(m2$proportion_mediated) &&
      grepl("no b3", m2$status))

cat(sprintf("\n%d passed, %d failed, %d skipped\n", passed, failed, skipped))
quit(status = if (failed > 0) 1L else 0L)
