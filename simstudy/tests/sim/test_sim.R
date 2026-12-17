#!/usr/bin/env Rscript
# simstudy/tests/sim/test_sim.R: tests of the simulator (simstudy/sim/)
#   Rscript simstudy/tests/sim/test_sim.R [--help]
# Simulates small datasets and checks them against what was asked for: pedigree kinship, allele frequencies, admixture
# proportions, tracts, gene dropping, observation error, the four traits (realised rates, planted effects recovered),
# K = 2 and K = 7, determinism, the command line. Every dataset is also run through the contract validator.
# Prints one line per check and "N passed, M failed"; exits 1 when any check failed. About a minute, under 150 MB of
# temporary files (TMPDIR), removed at the end.
argv <- commandArgs(TRUE)
if (any(argv %in% c("-h", "--help"))) { cat("Rscript simstudy/tests/sim/test_sim.R\n  tests of the simulator; no options; exit 1 on any failure\n"); quit(status = 0) }
if (length(argv)) { message("ERROR: unexpected argument(s): ", paste(argv, collapse = " ")); quit(status = 2) }
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
SS_ROOT <- normalizePath(file.path(here, "..", ".."))
source(file.path(SS_ROOT, "lib", "ss_lib.R")); source(file.path(SS_ROOT, "sim", "sim_lib.R"))
suppressPackageStartupMessages(library(survival))
npass <- 0L; nfail <- 0L
ok <- function(cond, what) { if (isTRUE(cond)) { npass <<- npass + 1L; cat("ok    ", what, "\n") } else { nfail <<- nfail + 1L; cat("FAIL  ", what, "\n") } }
throws <- function(expr) inherits(tryCatch({ suppressMessages(expr); NULL }, error = function(e) e), "error")
tmp <- tempfile("ss_test_sim_"); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE))
f0 <- ss_grid_factors()
cell <- function(i = 1L, ...) {                                    # a grid row: the centre with small sizes, then the overrides
    c0 <- setNames(as.list(f0$centre), f0$factor)
    ov <- c(list(...)); base <- list(n = 1500, m_bg = 400, m_null = 300, n_causal = 6, reps_per_block = 2, n_blocks = 3)
    for (k in names(base)) c0[[k]] <- base[[k]]; for (k in names(ov)) c0[[k]] <- ov[[k]]
    g <- as.data.table(c(list(cell_id = ss_cell_id(i), design = "special", stepped = "n"), lapply(c0, as.character)))
    f <- file.path(tmp, sprintf("grid_%d.tsv", i)); g <- g[rep(1L, i)]; g[, cell_id := ss_cell_id(seq_len(i))]; ss_fwrite(g, f); ss_read_grid(f)[i]
}
sim <- function(.name, ..., .i = 1L, .block = 1L, .args = list()) {     # dotted names: R would match n = to a formal called name
    d <- file.path(tmp, .name); .args <- utils::modifyList(list(marginal_n = 3000), .args)       # a small marginal-truth draw unless a test asks for more
    suppressMessages(do.call(ss_simulate_block, c(list(cell(.i, ...), .block, d), .args)))
    list(dir = d, ds = ss_open_dataset(d), valid = ss_validate_dataset(d))
}
md5 <- function(d) { f <- setdiff(list.files(d), "_DONE"); setNames(unname(tools::md5sum(file.path(d, f))), f) }

# --- pedigree templates: expected kinship and IBD ---
tp <- ss_sim_templates(); pk <- function(t, a, b) c(tp[[t]]$phi[a, b], tp[[t]]$ibd1[a, b], tp[[t]]$ibd2[a, b])
ok(isTRUE(all.equal(pk("trio", 1, 3), c(0.25, 1, 0))) && isTRUE(all.equal(pk("trio", 2, 3), c(0.25, 1, 0))), "parent-offspring: kinship 0.25, IBD1 1, IBD2 0")
ok(isTRUE(all.equal(pk("sibpair", 3, 4), c(0.25, 0.5, 0.25))) && isTRUE(all.equal(pk("nuclear4", 3, 4), c(0.25, 0.5, 0.25))), "full sibs: kinship 0.25, IBD1 0.5, IBD2 0.25")
ok(isTRUE(all.equal(pk("trio", 1, 2), c(0, 0, 0))), "spouses: unrelated")
ok(isTRUE(all.equal(pk("halfsib", 4, 5), c(0.125, 0.5, 0))) && isTRUE(all.equal(pk("grandparent", 1, 5), c(0.125, 0.5, 0))) && isTRUE(all.equal(pk("avuncular", 3, 6), c(0.125, 0.5, 0))),
   "second degree (half sibs, grandparent, avuncular): kinship 0.125, IBD1 0.5")
ok(isTRUE(all.equal(pk("cousins", 7, 8), c(0.0625, 0.25, 0))) && isTRUE(all.equal(pk("threegen", 7, 9), c(0.0625, 0.25, 0))), "first cousins: kinship 0.0625, IBD1 0.25")
ok(isTRUE(all.equal(pk("threegen", 1, 7), c(0.125, 0.5, 0))) && isTRUE(all.equal(pk("threegen", 4, 7), c(0.125, 0.5, 0))) && isTRUE(all.equal(pk("threegen", 7, 8), c(0.25, 0.5, 0.25))),
   "three generations: grandparent and aunt 0.125, sibs 0.25")
ok(all(vapply(tp, function(t) all(abs(t$phi - (t$ibd1 / 4 + t$ibd2 / 2)) < 1e-12), NA)), "every template: kinship = IBD1 / 4 + IBD2 / 2")
ok(identical(names(ss_sim_family_mix("mixed", 2L)), c("halfsib", "grandparent", "avuncular")) && identical(names(ss_sim_family_mix("trio", 3L)), "cousins") && throws(ss_sim_family_mix("clan", 1L)),
   "rel_degree 2 / 3 choose second- / third-degree templates; an unknown structure stops")

# --- the centre-like cell: families, frequencies, admixture, traits ---
A <- sim("a", fam_share = 0.4, n = 3000, m_bg = 1500, m_null = 600, n_causal = 8, .args = list(estimate_kinship = TRUE)); ds <- A$ds; s <- ds$samples; v <- ds$variants; K <- ds$K
ok(!length(A$valid), "centre-like cell (K = 3, families): the dataset passes ss_validate_dataset()")
ok(ds$n == 3000 && ds$m == 2108 && identical(lengths(ds$idx), c(bg = 1500L, null = 600L, causal = 8L)) && ds$reps == 2, "n, m, the three variant sets and the replicates are as asked")
ok(abs(mean(s$in_family) - 0.4) < 0.005 && all(table(s$fid[s$in_family == 1]) >= 2) && all(table(s$fid[s$in_family == 0]) == 1), "fam_share of the people are in families of >= 2; singletons are alone")
ok(setequal(unique(s$fam_type), c("sibpair", "parent_child_f", "parent_child_m", "trio", "nuclear4", "threegen", "single")), "fam_structure mixed uses every first-degree template")
kin <- ss_fread(file.path(ds$dir, "kinship.tsv")); rel <- kin[i < j]
po <- rbind(data.table(i = match(s$pid, s$iid), j = seq_len(ds$n)), data.table(i = match(s$mid, s$iid), j = seq_len(ds$n)))[!is.na(i)]
po[, `:=`(a = pmin(i, j), b = pmax(i, j))]; pk2 <- merge(po, rel, by.x = c("a", "b"), by.y = c("i", "j"), all.x = TRUE)
ok(nrow(po) > 100 && all(abs(pk2$kinship - 0.25) < 1e-12 & pk2$ibd1 == 1 & pk2$ibd2 == 0), "kinship.tsv: every parent-offspring pair has kinship 0.25, IBD1 1")
sib <- s[pid != "0" & mid != "0", .(iid, pid, mid, row = match(iid, s$iid))]; sp <- merge(sib, sib, by = c("pid", "mid"), allow.cartesian = TRUE)[row.x < row.y]
sk <- merge(sp, rel, by.x = c("row.x", "row.y"), by.y = c("i", "j"), all.x = TRUE)
ok(nrow(sp) > 50 && all(abs(sk$kinship - 0.25) < 1e-12 & sk$ibd1 == 0.5 & sk$ibd2 == 0.25), "kinship.tsv: every full-sib pair has kinship 0.25, IBD1 0.5, IBD2 0.25")
ok(all(rel[, s$fid[i] == s$fid[j]]) && identical(kin[i == j, kinship], rep(0.5, ds$n)), "kinship.tsv: related pairs are within families; self-kinship 0.5")
# genotypes against the pedigree
h <- ss_read_hap(ds, seq_len(ds$m), "true"); b1 <- h$al1 + 2L * (h$an1 - 1L); b2 <- h$al2 + 2L * (h$an2 - 1L)
fa <- match(s$pid, s$iid); ch <- which(!is.na(fa)); mo <- match(s$mid, s$iid); cm <- which(!is.na(mo))
from1 <- b1[ch, ] == b1[fa[ch], ]; from2 <- b1[ch, ] == b2[fa[ch], ]
ok(all(from1 | from2) && all(b2[cm, ] == b1[mo[cm], ] | b2[cm, ] == b2[mo[cm], ]), "gene dropping: haplotype 1 is copied from the father's haplotypes and haplotype 2 from the mother's (allele and background)")
inf <- from1 != from2; sw <- rowSums(inf[, -1] & inf[, -ncol(inf)] & (from1[, -1] != from1[, -ncol(from1)]))
ok(abs(mean(from1[inf]) - 0.5) < 0.03 && mean(sw) > 5 && mean(sw) < 80, "gene dropping: both parental haplotypes are transmitted equally often, with recombination between them")
ke <- ss_fread(file.path(ds$dir, "kinship_est.tsv")); kk <- merge(rel, ke[, .(i, j, est = kinship)], by = c("i", "j"), all.x = TRUE)
ok(!anyNA(kk[kinship == 0.25, est]) && abs(kk[kinship == 0.25 & ibd1 == 1, mean(est)] - 0.25) < 0.01 && abs(kk[ibd2 == 0.25, mean(est)] - 0.25) < 0.015,
   sprintf("kinship estimated from the genotypes: parent-offspring %.3f, sibs %.3f (expected 0.25)", kk[kinship == 0.25 & ibd1 == 1, mean(est)], kk[ibd2 == 0.25, mean(est)]))
ok(abs(kk[kinship == 0.125, mean(est, na.rm = TRUE)] - 0.125) < 0.015 && abs(ke[i == j, mean(kinship)] - 0.5) < 0.01, "estimated kinship: second-degree pairs near 0.125, self near 0.5")
unrel <- ke[i < j][!rel, on = c("i", "j")]
ok(nrow(unrel) < 0.01 * ds$n^2 / 2, sprintf("estimated kinship: only %d unrelated pairs of %.1e reach 0.04 (noise of 1,500 markers)", nrow(unrel), ds$n^2 / 2))
# allele frequencies
AF <- as.matrix(v[, paste0("af_", 1:K), with = FALSE]); fnd <- which(s$pid == "0" & s$mid == "0")
obs <- sapply(1:K, function(k) (colSums(h$al1[fnd, ] * (h$an1[fnd, ] == k)) + colSums(h$al2[fnd, ] * (h$an2[fnd, ] == k))) / (colSums(h$an1[fnd, ] == k) + colSums(h$an2[fnd, ] == k)))
cnt <- sapply(1:K, function(k) colSums(h$an1[fnd, ] == k) + colSums(h$an2[fnd, ] == k)); z <- (obs - AF) / sqrt(AF * (1 - AF) / cnt)
ok(cor(as.vector(obs), as.vector(AF)) > 0.995 && abs(mean(z)) < 0.05 && abs(sd(z) - 1) < 0.05, sprintf("allele frequency on each background matches af_<k> (z mean %.3f, SD %.3f)", mean(z), sd(z)))
bg <- ds$idx$bg; pbar <- rowMeans(AF[bg, ]); fst_hat <- sum(apply(AF[bg, ], 1, var)) / sum(pbar * (1 - pbar))
ok(abs(fst_hat - 0.05) < 0.006, sprintf("background variants: Balding-Nichols Fst %.4f (asked 0.05)", fst_hat))
te <- c(ds$idx$null, ds$idx$causal); gap <- mean(AF[te, K] - rowMeans(AF[te, -K, drop = FALSE]))
ok(abs(gap - 0.05) < 0.006 && abs(mean(AF[te, 1]) - 0.05) < 0.004, sprintf("tested variants: base frequency 0.05 and local gap %.4f on the focal background (asked 0.05)", gap))
ok(max(abs(v$af_obs - colMeans(h$al1 + h$al2) / 2)) < 1e-6, "af_obs is the sample's ALT frequency")
ok(all(v$chr[bg] %in% 1:6) && all(v$chr[ds$idx$null] %in% 7:12) && all(v$chr[ds$idx$causal] %in% 13:22) && !is.unsorted(order(v$chr, v$pos)), "null variants share no chromosome with causal or background variants; sorted by chr, pos")
# admixture
Q <- as.matrix(s[, paste0("q_", 1:K), with = FALSE]); Qh <- as.matrix(s[, paste0("qhat_", 1:K), with = FALSE]); adm <- s$group == "MIX" & s$in_family == 0
ok(max(abs(colMeans(Q) - c(0.45, 0.45, 0.10))) < 0.02, sprintf("mean global ancestry %s (asked 0.45, 0.45, 0.10)", paste(round(colMeans(Q), 3), collapse = ", ")))
ok(abs(mean(s$group[s$in_family == 0] == "MIX") - 0.6) < 0.03 && setequal(ds$groups, c("G1", "G2", "G3", "MIX")), "frac_admixed of the singletons are admixed (group MIX); the others form G1..GK")
ok(max(abs(apply(Q[adm, ], 2, var) / (c(0.45, 0.45, 0.10) * c(0.55, 0.55, 0.90) / 11) - 1)) < 0.15, "admixed people: the spread of global ancestry is the Dirichlet's (concentration 10)")
ok(all(Q[s$group != "MIX", ] %in% c(0, 1)) && all(h$an1[s$group == "G2", ] == 2L) && all(h$an2[s$group == "G2", ] == 2L), "single-background people carry that background at every site")
tl <- mean(rowMeans((h$an1 == K) + (h$an2 == K)) / 2 - Q[, K])
ok(cor(as.vector(Qh), as.vector(Q)) > 0.97 && abs(tl) < 0.005 && max(abs(Qh - cbind(rowMeans((h$an1 == 1) + (h$an2 == 1)), rowMeans((h$an1 == 2) + (h$an2 == 2)), rowMeans((h$an1 == 3) + (h$an2 == 3))) / 2)) < 1e-9,
   "qhat is the share of called local ancestry and tracks the true global ancestry")
# tracts: switches per Morgan on admixed founders = gen_admix * (1 - sum q^2)
dM <- c(0, diff(v$pos) / 1e8); same <- c(FALSE, v$chr[-1] == v$chr[-ds$m]); ia <- which(adm)
swc <- rowSums(h$an1[ia, same] != h$an1[ia, which(same) - 1L]) + rowSums(h$an2[ia, same] != h$an2[ia, which(same) - 1L])
expd <- 2 * sum(1 - exp(-10 * dM[same])) * (1 - rowSums(Q[ia, ]^2))
ok(abs(sum(swc) / sum(expd) - 1) < 0.05, sprintf("local-ancestry tracts: %.3f x the expected number of switches at 10 generations", sum(swc) / sum(expd)))
ho <- ss_read_hap(ds, seq_len(ds$m), "obs"); ok(identical(ho, h) && !file.exists(file.path(ds$dir, "hapdose_obs.bin")), "no call error, no dosage noise: hap_obs equals hap_true and there is no dosage file")
# the writer: the simulator's bytes equal what the lib's ss_hap_append() writes
f2 <- file.path(tmp, "rewrite.bin"); w <- ss_hap_open(f2); ss_hap_append(w, h$al1[, 1:700], h$al2[, 1:700], h$an1[, 1:700], h$an2[, 1:700]); ss_hap_append(w, h$al1[, 701:ds$m], h$al2[, 701:ds$m], h$an1[, 701:ds$m], h$an2[, 701:ds$m]); ss_hap_close(w)
ok(identical(unname(tools::md5sum(f2)), unname(tools::md5sum(file.path(ds$dir, "hap_true.bin")))), "hap_true.bin is byte-identical to the lib writer's output for the same matrices")
unlink(f2)
# traits
ph <- fread(file.path(ds$dir, "pheno.tsv.gz")); rz <- ss_read_kv(file.path(ds$dir, "dataset.meta.tsv"))
ok(all(sapply(1:2, function(r) abs(mean(ss_pheno(ds, "binary", r)$y) - 0.10) < 1 / ds$n)), "binary: realised prevalence equals the asked 0.10 in every replicate")
ok(all(sapply(1:2, function(r) { e <- ss_pheno(ds, "tte", r); abs(mean(e$event_code == 1) - 0.18) <= 1.5 / ds$n && all(e$event_code != 2) && all(e$time > 0) })), "tte: realised event rate equals the asked 0.18; no competing event")
ok(all(sapply(1:2, function(r) { y <- ss_pheno(ds, "mrd", r)$y; abs(mean(y < 0.01) - 0.75) < 1 / ds$n && abs(mean(y == 0) - 0.375) < 0.03 && all(y >= 0) })), "mrd: 75 % below 0.01, half of those exactly zero")
y <- ss_pheno(ds, "mrd", 1)$y; pos <- y[y >= 0.01]
ok(abs(median(pos) - 1.01) < 0.03 && abs(mad(pos) - 0.3) < 0.04 && mean(pos > 1.01 + 0.3 * 4) > 0.005 && mean(pos > 1.01 + 0.3 * 4) < 0.04, "mrd: the positives are roughly normal (median 1, SD 0.3) with a few extreme values")
ok(SS_TRAITS[["mrd"]] == "quantitative" && ss_pheno(ds, "mrd", 1)$type == "quantitative", "mrd is read as a quantitative trait")
ok(abs(as.numeric(rz$sim.prevalence_realised) - 0.1) < 1e-3 && rz$sim.fam_templates != "" && as.integer(rz$sim.related_pairs) == nrow(rel) && rz$grid.fst == "0.05" && rz$sim.gen_admix == "10", "dataset.meta.tsv records the grid row, the extra arguments and the realised values")
rm(h, ho, b1, b2, from1, from2, inf); gc(verbose = FALSE) -> .g; unlink(A$dir, recursive = TRUE)

# --- planted effects are recovered; relatives share the polygenic part ---
B <- sim("b", n = 6000, m_bg = 20, m_null = 20, n_causal = 10, maf = 0.2, maf_pattern = "similar", h2_bg = 0, fam_share = 0, effect_quant = 0.01, effect_binary = 0.35, effect_tte = 0.3,
         prevalence = 0.3, event_rate = 0.5, baseline_anc = 1, reps_per_block = 1); ds <- B$ds; s <- ds$samples
hc <- ss_read_hap(ds, ds$idx$causal, "true"); G <- ss_dose(hc); tr <- ds$truth; cov <- cbind(q3 = s$q_3, q2 = s$q_2, x1 = s$x1, x2 = s$x2)
bt <- function(t) tr[trait == t & k == 1, beta]
ok(!length(B$valid) && isTRUE(all.equal(unique(bt("quant")), sqrt(0.01 / (2 * 0.2 * 0.8)))) && all(bt("binary") == 0.35) && all(bt("tte") == 0.3) && all(tr$pattern == "shared") && nrow(tr) == 4 * 10 * 3,
   "truth.tsv: shared effects on every background; quant effect = sqrt(variance explained / 2pq)")
fq <- summary(lm(ss_pheno(ds, "quant", 1)$y ~ G + cov))$coefficients
ok(abs(mean(fq[2:11, 1]) - bt("quant")[1]) < 4 * sqrt(mean(fq[2:11, 2]^2) / 10) && abs(fq["covq3", 1] - 1) < 4 * fq["covq3", 2],
   sprintf("quant: mean estimated allele effect %.4f (truth %.4f); baseline shift per unit of focal ancestry %.2f (asked 1)", mean(fq[2:11, 1]), bt("quant")[1], fq["covq3", 1]))
fb <- summary(glm(ss_pheno(ds, "binary", 1)$y ~ G + cov, family = binomial()))$coefficients
ok(abs(mean(fb[2:11, 1]) - 0.35) < 4 * sqrt(mean(fb[2:11, 2]^2) / 10), sprintf("binary: mean estimated log odds ratio %.3f (truth 0.35)", mean(fb[2:11, 1])))
e <- ss_pheno(ds, "tte", 1); fc <- summary(coxph(Surv(e$time, e$event) ~ G + cov))$coefficients
ok(abs(mean(fc[1:10, 1]) - 0.3) < 4 * sqrt(mean(fc[1:10, 3]^2) / 10), sprintf("tte: mean estimated log hazard ratio %.3f (truth 0.3)", mean(fc[1:10, 1])))
fm <- summary(lm(I(ss_pheno(ds, "mrd", 1)$y >= 0.01) ~ G + cov))$coefficients
ok(all(fm[2:11, 1] > 0) && mean(fm[2:11, 3]) > 2, "mrd: the causal alleles raise the chance of a positive value")
unlink(B$dir, recursive = TRUE)
C <- sim("c", n = 4000, m_bg = 1500, m_null = 20, n_causal = 0, h2_bg = 0.5, fam_share = 0.5, fam_structure = "sibpair", baseline_anc = 0, reps_per_block = 2); ds <- C$ds; s <- ds$samples
rq <- residuals(lm(ss_pheno(ds, "quant", 1)$y ~ s$x1 + s$x2)); i1 <- seq(1, 2000, 2); cs <- cor(rq[i1], rq[i1 + 1]); cu <- cor(rq[2001:2999], rq[2002:3000])
ok(!length(C$valid) && nrow(ds$truth) == 0 && all(s$fid[i1] == s$fid[i1 + 1]) && abs(cs - 0.25) < 0.07 && abs(cu) < 0.07, sprintf("polygenic part (h2 0.5): sib correlation %.3f (expected 0.25), unrelated %.3f; a dataset without causal variants is valid", cs, cu))
pv <- sapply(1:2, function(r) residuals(lm(ss_pheno(ds, "quant", r)$y ~ s$x1 + s$x2))); ok(abs(cor(pv[, 1], pv[, 2])) < 0.06 && abs(var(pv[, 1]) - 1) < 0.08, "replicates have independent polygenic and residual parts; trait variance near 1")
unlink(C$dir, recursive = TRUE)

# --- marginal truth (S8 / verifier S9): binary and tte effects are not collapsible ---
Mg <- sim("mg", n = 20000, m_bg = 300, m_null = 20, n_causal = 20, maf = 0.2, maf_pattern = "similar", fam_share = 0, h2_bg = 0.5, effect_binary = 0.55, effect_tte = 0.5,
          effect_pattern = "focal", reps_per_block = 1, .args = list(marginal_n = 50000)); ds <- Mg$ds; tr <- ds$truth; s <- ds$samples
mk <- function(t) tr[trait == t & k == 3]
ok(!length(Mg$valid) && all(c("beta_marginal", "beta_marginal_se") %in% names(tr)) && all(tr[trait %in% c("quant", "mrd"), beta_marginal == beta & beta_marginal_se == 0]) &&
   all(tr[beta == 0, beta_marginal == 0]) && all(mk("binary")$beta_marginal < 0.55 - 4 * mk("binary")$beta_marginal_se) && all(mk("tte")$beta_marginal < 0.5 - 4 * mk("tte")$beta_marginal_se) &&
   uniqueN(mk("tte")$beta_marginal) == 1L,
   sprintf("truth.tsv: beta_marginal = beta for quant / mrd and 0 where beta is 0; attenuated for binary %.3f (conditional 0.55) and tte %.3f (0.5), one value per background", mk("binary")$beta_marginal[1], mk("tte")$beta_marginal[1]))
hc <- ss_read_hap(ds, ds$idx$causal, "true"); A3 <- ss_anc_dose(hc, 3); Z <- cbind(s$x1, s$x2, s$sex, s$q_2, s$q_3)
e <- ss_pheno(ds, "tte", 1); yb <- ss_pheno(ds, "binary", 1)$y; Dk <- ss_anc_dose(hc, 3)
one <- function(t) { r <- t(sapply(seq_along(ds$idx$causal), function(j) { D <- sapply(1:3, function(k) Dk[[k]][, j])
    cf <- if (t == "binary") summary(glm(yb ~ D + Z, family = binomial()))$coefficients["D3", 1:2] else summary(coxph(Surv(e$time, e$event) ~ D + Z))$coefficients["D3", c(1, 3)]; cf }))
    c(b = sum(r[, 1] / r[, 2]^2) / sum(1 / r[, 2]^2), se = 1 / sqrt(sum(1 / r[, 2]^2))) }
ob <- one("binary"); ot <- one("tte")
okm <- function(o, m, cond) abs(o[["b"]] - m$beta_marginal[1]) < 3 * sqrt(o[["se"]]^2 + m$beta_marginal_se[1]^2) && cond - o[["b"]] > 3 * o[["se"]]
ok(okm(ob, mk("binary"), 0.55) && okm(ot, mk("tte"), 0.5),
   sprintf("one-variant fits on a simulated dataset (n 20,000) estimate the marginal truth, not the conditional: binary %.3f (marginal %.3f, conditional 0.55), tte %.3f (marginal %.3f, conditional 0.5)", ob[["b"]], mk("binary")$beta_marginal[1], ot[["b"]], mk("tte")$beta_marginal[1]))
cf_ <- list.files(tmp, "^truth_marginal_.*\\.tsv$"); km <- ss_read_kv(file.path(Mg$dir, "dataset.meta.tsv"))
ok(length(cf_) >= 1L && any(grepl(km$sim.marginal_key, cf_, fixed = TRUE)) && km$sim.marginal_n == "50000", "the marginal truth is cached beside the block folders under the key recorded in dataset.meta.tsv")
mt0 <- file.mtime(file.path(tmp, paste0("truth_marginal_", km$sim.marginal_key, ".tsv")))
Mg2 <- sim("mg2", .block = 2L, n = 20000, m_bg = 300, m_null = 20, n_causal = 20, maf = 0.2, maf_pattern = "similar", fam_share = 0, h2_bg = 0.5, effect_binary = 0.55, effect_tte = 0.5,
           effect_pattern = "focal", reps_per_block = 1, .args = list(marginal_n = 50000))
ok(isTRUE(all.equal(Mg2$ds$truth, tr, check.attributes = FALSE)) && identical(file.mtime(file.path(tmp, paste0("truth_marginal_", km$sim.marginal_key, ".tsv"))), mt0), "another block of the same cell reads the cached marginal truth: the same truth.tsv, computed once")
rm(hc, A3, Dk); unlink(c(Mg$dir, Mg2$dir), recursive = TRUE)
nph <- cell(1, nonph = "late", n_causal = 4, maf = 0.2); tn <- ss_sim_effects(sprintf("v%d", 1:4), 3, "shared", 0.004, 0.3, 0.5, 0.2)
ml <- ss_sim_marginal_truth(nph, tn, 20000)
ok(nrow(ml) == 6 && all(ml[trait == "tte", beta_marginal > 0.05 & beta_marginal < 0.45]) && all(ml$n_variants == 4L), sprintf("nonph late: the tte marginal truth is the event-weighted average log HR, between 0 and the late-side 0.5 (%.3f)", mean(ml[trait == "tte", beta_marginal])))

# --- null variants are null given global ancestry, and confounded without it (the planted problem is there) ---
N <- sim("n", n = 3000, m_bg = 300, m_null = 1500, n_causal = 6, fam_share = 0, baseline_anc = 1.5, af_gap_local = 0.2, fst = 0.1, maf = 0.2, reps_per_block = 1); ds <- N$ds; s <- ds$samples
chi <- function(y, G, X) { X <- cbind(1, X); ry <- y - X %*% qr.solve(X, y); RG <- G - X %*% qr.solve(X, G); r <- as.numeric(crossprod(RG, ry)) / sqrt(colSums(RG^2) * sum(ry^2)); (ds$n - ncol(X) - 1) * r^2 / (1 - r^2) }
Gn <- ss_dose(ss_read_hap(ds, ds$idx$null)); yq <- ss_pheno(ds, "quant", 1)$y
adj <- chi(yq, Gn, cbind(s$q_2, s$q_3, s$x1, s$x2)); raw <- chi(yq, Gn, cbind(s$x1, s$x2)); cau <- chi(yq, ss_dose(ss_read_hap(ds, ds$idx$causal)), cbind(s$q_2, s$q_3, s$x1, s$x2))
ok(!length(N$valid) && abs(mean(adj) - 1) < 0.12 && mean(adj > qchisq(0.95, 1)) < 0.07, sprintf("null variants, quant, adjusted for global ancestry: mean chi-square %.3f, %.3f below p 0.05 (1,500 variants)", mean(adj), mean(adj > qchisq(0.95, 1))))
ok(mean(raw) > 1.5 && min(cau) > 5, sprintf("without the ancestry adjustment the same tests are inflated (mean chi-square %.2f); the causal variants are associated (smallest chi-square %.1f)", mean(raw), min(cau)))
rm(Gn); unlink(N$dir, recursive = TRUE)

# --- effect patterns, variance ratio, K = 2 and K = 7 ---
D <- sim("d", n = 800, k_anc = 7, minority_share = 0.05, effect_pattern = "graded", effect_binary = 0.6, frac_admixed = 0, var_anc_ratio = 4, h2_bg = 0, n_causal = 4, baseline_anc = 0, fam_share = 0.3, fam_structure = "threegen")
ds <- D$ds; s <- ds$samples
ok(!length(D$valid) && ds$K == 7 && length(ds$anc) == 7 && all(paste0("qhat_", 1:7) %in% names(s)), "K = 7: the dataset is valid")
ok(isTRUE(all.equal(ds$truth[trait == "binary" & variant_id == variant_id[1], beta], 0.6 * (0:6) / 6)) && all(ds$truth$pattern == "graded"), "graded effect: 0 on background 1 rising linearly to the full effect on background K")
ok(all(s$group != "MIX") && all(table(s$fid, s$group)[s$fid[s$in_family == 1], ] %in% c(0, 10)), "frac_admixed 0: no admixed people; a three-generation family (10 people) stays in one ancestry group")
h7 <- ss_read_hap(ds, 1:50); ok(max(h7$an1, h7$an2) <= 7 && abs(mean(as.matrix(s[, "q_7"])) - 0.05) < 0.03, "K = 7: backgrounds 1..7, the focal background near its 5 % share")
D2 <- sim("d2", n = 6000, frac_admixed = 0, var_anc_ratio = 4, h2_bg = 0, n_causal = 0, baseline_anc = 0, fam_share = 0, minority_share = 0.3, m_bg = 10, m_null = 10, reps_per_block = 1); s <- D2$ds$samples
r <- residuals(lm(ss_pheno(D2$ds, "quant", 1)$y ~ s$x1 + s$x2 + s$group)); vr <- var(r[s$group == "G3"]) / var(r[s$group != "G3"])
ok(abs(vr / 4 - 1) < 0.12, sprintf("var_anc_ratio 4: residual variance ratio focal group / others %.2f", vr)); unlink(c(D$dir, D2$dir), recursive = TRUE)
E <- sim("e", n = 900, k_anc = 2, minority_share = 0.2, effect_pattern = "opposite", frac_admixed = 1, quant_shape = "skew", fam_structure = "trio"); ds <- E$ds
ok(!length(E$valid) && ds$K == 2 && identical(ds$groups, "MIX"), "K = 2, everyone admixed: the dataset is valid with the single group MIX")
ok(all(ds$truth[trait == "tte" & k == 1, beta] == -0.25) && all(ds$truth[trait == "tte" & k == 2, beta] == 0.25), "opposite effect: + on the focal background, - on background 1")
qs <- ss_pheno(ds, "quant", 1)$y; rs <- residuals(lm(qs ~ ds$samples$q_2 + ds$samples$x1)); ok(mean(((rs - mean(rs)) / sd(rs))^3) > 0.5, "quant_shape skew: the residual is right-skewed")
Ef <- cell(1, k_anc = 4, effect_pattern = "focal"); tf <- ss_sim_effects(c("v1", "v2"), 4, "focal", 0.004, 0.3, 0.25, 0.05)
ok(all(tf[k < 4, beta] == 0) && all(tf[trait == "binary" & k == 4, beta] == 0.3) && nrow(tf) == 4 * 2 * 4, "focal effect: background K only"); unlink(E$dir, recursive = TRUE)

# --- relatedness degree, enrichment of the minority in families ---
F2 <- sim("f2", rel_degree = 2, fam_share = 0.3, m_bg = 50, m_null = 50); k2 <- ss_fread(file.path(F2$dir, "kinship.tsv"))[i < j]
ok(!length(F2$valid) && all(k2$kinship == 0.125) && all(F2$ds$samples$pid == "0") && setequal(unique(F2$ds$samples$fam_type), c("halfsib", "grandparent", "avuncular", "single")), "rel_degree 2: every related pair is second-degree (connecting relatives are not in the dataset)")
F3 <- sim("f3", rel_degree = 3, fam_share = 0.3, m_bg = 50, m_null = 50); k3 <- ss_fread(file.path(F3$dir, "kinship.tsv"))[i < j]
ok(!length(F3$valid) && all(k3$kinship == 0.0625 & k3$ibd1 == 0.25) && nrow(k3) == sum(F3$ds$samples$in_family) / 2, "rel_degree 3: every related pair is a first-cousin pair")
F4 <- sim("f4", n = 4000, fam_share = 0.15, fam_minority_enrich = 0.5, m_bg = 30, m_null = 30); s <- F4$ds$samples
ok(!length(F4$valid) && abs(sum(s$q_3[s$in_family == 1]) / sum(s$q_3) - 0.5) < 0.06 && abs(mean(s$q_3) - 0.10) < 0.02, sprintf("fam_minority_enrich 0.5: %.2f of the focal background's ancestry sits in families, overall share still %.3f", sum(s$q_3[s$in_family == 1]) / sum(s$q_3), mean(s$q_3)))
F5 <- sim("f5", fam_share = 0, m_bg = 30, m_null = 30); ok(!length(F5$valid) && all(F5$ds$samples$in_family == 0) && nrow(ss_fread(file.path(F5$dir, "kinship.tsv"))) == F5$ds$n, "fam_share 0: nobody is related; kinship.tsv is the diagonal")
unlink(c(F2$dir, F3$dir, F4$dir, F5$dir), recursive = TRUE)

# --- observation error ---
O <- sim("o", n = 1200, la_error = 0.05, dosage_noise = 0.10, maf = 0.2); ds <- O$ds; ht <- ss_read_hap(ds, seq_len(ds$m), "true"); ho <- ss_read_hap(ds, seq_len(ds$m)); hd <- ss_read_hapdose(ds, seq_len(ds$m))
ok(!length(O$valid) && file.exists(file.path(ds$dir, "hapdose_obs.bin")), "call error + dosage noise: the dataset is valid and has hapdose_obs.bin")
er <- mean(c(ht$an1 != ho$an1, ht$an2 != ho$an2)); ok(abs(er - 0.05) < 0.002, sprintf("la_error 0.05: %.4f of the haplotype-sites carry a wrong background", er))
ok(all(ho$al1 == (hd$d1 >= 0.5)) && mean(ho$al1 != ht$al1) > 0.001 && mean(ho$al1 != ht$al1) < 0.05, "dosage noise: the hard call is the dosage rounded; a few calls differ from the truth")
bgv <- ds$idx$bg; r2 <- cor(as.vector(hd$d1[, bgv]), as.vector(ht$al1[, bgv]))^2; r2v <- mean(sapply(bgv[1:200], function(j) cor(hd$d1[, j], ht$al1[, j])^2))
ok(abs(r2v - 0.90) < 0.03 && r2 > 0.88, sprintf("dosage_noise 0.10: per-variant squared correlation of dosage and truth %.3f (asked 0.90)", r2v))
cal <- tapply(as.vector(ht$al1[, bgv]), cut(as.vector(hd$d1[, bgv]), c(-0.01, 0.2, 0.4, 0.6, 0.8, 1)), mean); mid <- tapply(as.vector(hd$d1[, bgv]), cut(as.vector(hd$d1[, bgv]), c(-0.01, 0.2, 0.4, 0.6, 0.8, 1)), mean)
ok(max(abs(cal - mid)) < 0.03, "the dosage is calibrated: P(ALT | dosage) = dosage")
qh <- as.matrix(ds$samples[, paste0("qhat_", 1:3), with = FALSE]); ok(max(abs(qh[, 3] - rowMeans((ho$an1 == 3) + (ho$an2 == 3)) / 2)) < 1e-9, "qhat uses the observed (erroneous) calls")
rm(ht, ho, hd); unlink(O$dir, recursive = TRUE)
# F13a: the dosage is Berkson-like (calibrated), not classical "truth + noise": E[true dose | observed dose] = observed dose,
# so regressing the truth on the dosage gives slope 1 (classical error would give slope 1 on the other regression)
O2 <- sim("o2", dosage_noise = 0.20, maf = 0.2, fam_share = 0.3); ds <- O2$ds; ix <- c(ds$idx$null, ds$idx$causal, ds$idx$bg)
gt <- as.vector(ss_dose(ss_read_hap(ds, ix, "true"))); hd2 <- ss_read_hapdose(ds, ix); gd <- as.vector(hd2$d1 + hd2$d2); rm(hd2)
bins <- cut(gd, seq(-0.001, 2.001, length.out = 9)); calg <- tapply(gt, bins, mean); midg <- tapply(gd, bins, mean); nb <- tabulate(bins, 8)
sl <- coef(lm(gt ~ gd)); sr <- coef(lm(gd ~ gt))
ok(!length(O2$valid) && max(abs(calg - midg)[nb > 500], na.rm = TRUE) < 0.03 && abs(sl[2] - 1) < 0.02 && abs(sl[1]) < 0.01 && sr[2] < 0.9,
   sprintf("dosage_noise 0.20 (F13a): calibrated, Berkson-like: mean true dose given the dosage = the dosage (largest bin gap %.3f), slope of truth on dosage %.3f, while the dosage on the truth is attenuated (%.3f)", max(abs(calg - midg)[nb > 500], na.rm = TRUE), sl[2], sr[2]))
fo <- ds$samples$pid != "0"; kids <- rep(fo, length(ix)); slk <- coef(lm(gt[kids] ~ gd[kids]))[2]
ok(abs(slk - 1) < 0.04, sprintf("the calibration holds for children of parents in the dataset too (slope %.3f): the dosage is drawn from the haplotype's own background frequency", slk))
unlink(O2$dir, recursive = TRUE)

# --- time to event: censoring patterns, non-proportional hazards, competing events, delayed entry ---
for (cz in c("admin", "anc_dependent")) { T1 <- sim(paste0("t_", cz), censoring = cz, m_bg = 30, m_null = 30, event_rate = 0.3); e <- ss_pheno(T1$ds, "tte", 1)
    ok(!length(T1$valid) && abs(mean(e$event) - 0.3) <= 1.5 / T1$ds$n && (cz != "admin" || length(unique(e$time[e$event == 0])) == 1L), paste0("censoring ", cz, ": valid, event rate as asked", if (cz == "admin") ", one censoring time" else ""))
    if (cz == "anc_dependent") { fu <- e$time[e$event == 0]; qk <- T1$ds$samples$q_3[e$event == 0]; ok(cor(fu, qk) < -0.05, "censoring anc_dependent: the focal background's people are followed for less time") }
    unlink(T1$dir, recursive = TRUE) }
T2 <- sim("t_comp", competing_rate = 0.3, event_rate = 0.3, m_bg = 30, m_null = 30); e <- ss_pheno(T2$ds, "tte", 2)
ok(!length(T2$valid) && abs(mean(e$event_code == 1) - 0.3) <= 2 / T2$ds$n && abs(mean(e$event_code == 2) - 0.3) <= 0.01 && all(e$event == (e$event_code == 1)), sprintf("competing events: event share %.3f and competing share %.3f (asked 0.30, 0.30)", mean(e$event_code == 1), mean(e$event_code == 2)))
ok(throws(sim("t_bad", competing_rate = 0.3, event_rate = 0.8, m_bg = 30, m_null = 30)) && !file.exists(file.path(tmp, "t_bad", "_DONE")), "event_rate + competing_rate >= 1 stops, and leaves no _DONE")
unlink(c(T2$dir, file.path(tmp, "t_bad")), recursive = TRUE)
for (np in c("early", "late")) { T3 <- sim(paste0("t_", np), n = 6000, nonph = np, n_causal = 10, maf = 0.2, maf_pattern = "similar", effect_tte = 0.5, event_rate = 0.6, h2_bg = 0, fam_share = 0, m_bg = 10, m_null = 10, reps_per_block = 1)
    ds <- T3$ds; e <- ss_pheno(ds, "tte", 1); g <- rowSums(ss_dose(ss_read_hap(ds, ds$idx$causal, "true"))); ts <- as.numeric(ss_read_kv(file.path(ds$dir, "dataset.meta.tsv"))$sim.tte_change_point); X <- cbind(ds$samples$q_3, ds$samples$x1, ds$samples$x2)
    be <- coef(coxph(Surv(pmin(e$time, ts), e$event * (e$time <= ts)) ~ g + X))[1]; late <- e$time > ts; bl <- coef(coxph(Surv(e$time[late], e$event[late]) ~ g[late] + X[late, ]))[1]
    ok(!length(T3$valid) && abs(mean(e$time[e$event == 1] <= ts) - 0.5) < 0.1 && if (np == "early") be > 0.4 && abs(bl) < 0.1 else abs(be) < 0.1 && bl > 0.4, sprintf("nonph %s: log hazard ratio %.2f before and %.2f after the change point (truth 0.5 on the %s side, 0 on the other)", np, be, bl, np))
    unlink(T3$dir, recursive = TRUE) }
# F16 shapes: the per-allele log hazard ratio in the three windows cut at the recorded t25 and t75
for (np in c("delayed_converging", "smooth")) { T3 <- sim(paste0("t_", np), n = 6000, nonph = np, n_causal = 10, maf = 0.2, maf_pattern = "similar", effect_tte = 0.5, event_rate = 0.6, h2_bg = 0, fam_share = 0, m_bg = 10, m_null = 10, reps_per_block = 1)
    ds <- T3$ds; e <- ss_pheno(ds, "tte", 1); g <- rowSums(ss_dose(ss_read_hap(ds, ds$idx$causal, "true"))); cp <- ss_read_kv(file.path(ds$dir, "dataset.meta.tsv"))$sim.tte_change_point
    ts <- as.numeric(strsplit(cp, "/", fixed = TRUE)[[1]]); d <- data.frame(time = e$time, event = e$event, g = g, q3 = ds$samples$q_3, x1 = ds$samples$x1, x2 = ds$samples$x2)
    sp <- survSplit(Surv(time, event) ~ ., data = d, cut = ts, episode = "ep"); bw <- coef(coxph(Surv(tstart, time, event) ~ g:factor(ep) + q3 + x1 + x2, data = sp))[paste0("g:factor(ep)", 1:3)]
    want <- if (np == "delayed_converging") c(0, 0.5, -0.125) else c(0.5, NA, 0)
    okw <- if (np == "delayed_converging") all(abs(bw - want) < 0.1) else abs(bw[1] - 0.5) < 0.1 && abs(bw[3]) < 0.1 && bw[2] > 0.08 && bw[2] < 0.42
    ok(!length(T3$valid) && length(ts) == 2L && ts[1] < ts[2] && okw && abs(mean(e$event) - 0.6) <= 1.5 / ds$n,
       sprintf("nonph %s: log hazard ratio %.2f / %.2f / %.2f before t25, between, after t75 (truth %s); t25/t75 recorded; event rate as asked", np, bw[1], bw[2], bw[3],
               if (np == "smooth") "0.5 / fading / 0" else "0 / 0.5 / -0.125"))
    unlink(T3$dir, recursive = TRUE) }
pw <- .ss_tte_piecewise(rep(2, 5), c(-1, -0.5, 0, 0.5, 1), rep(0, 5), c(0.1, 0.5, 1, 2, 4), 1.2, c(0.3, 1), c(1, 1, 1), c(0, 0, 0))
ok(isTRUE(all.equal(pw, (c(0.1, 0.5, 1, 2, 4) / (2 * exp(c(-1, -0.5, 0, 0.5, 1))))^(1 / 1.2))), "the piecewise inversion with a constant weight is the Weibull inversion")
sm <- .ss_tte_piecewise(rep(1, 3), c(1.5, 1.5, 1.5), rep(0, 3), c(0.2, 1, 3), 1.2, c(0.5, 2), c(1, 1 + log(0.5) / log(4), 0), c(0, -1 / log(4), 0))
Hn <- function(t) integrate(function(s) exp(1.5 * pmin(1, pmax(0, 1 - log(s / 0.5) / log(4)))) * 1.2 * s^0.2, 0, t)$value
ok(max(abs(sapply(sm, Hn) - c(0.2, 1, 3))) < 1e-5, "the smooth shape's closed-form inversion agrees with numerical integration of its hazard")
# F08c frailty misfit: the law changes, the variance and the rank order (so the kinship dependence) do not
set.seed(11); u0 <- rnorm(20000); V <- 0.3 / 0.7 * pi^2 / 6
fm <- lapply(setNames(nm = c("gamma", "positive_stable", "two_point", "heavy")), function(ty) .ss_frailty_misfit(u0, V, ty))
sk <- function(x) mean((x - mean(x))^3) / sd(x)^3; ku <- function(x) mean((x - mean(x))^4) / var(x)^2
ok(all(vapply(fm, function(x) abs(var(x) - V) < 1e-8 && abs(mean(x)) < 1e-10 && all(diff(x[order(u0)]) >= 0), NA)) && identical(.ss_frailty_misfit(u0, V, "none"), u0),
   "frailty_misfit: every law keeps the Gaussian part's variance, mean 0 and rank order; none returns it unchanged")
ok(sk(fm$gamma) < -0.3 && length(unique(fm$two_point)) == 2L && abs(mean(fm$two_point > 0) - 0.2) < 1e-9 && ku(fm$heavy) > 5 && sk(fm$positive_stable) > 0.3,
   sprintf("frailty_misfit: log gamma left-skewed (%.2f), two-point 20 %% high, heavy kurtosis %.1f, log positive stable right-skewed (%.2f)", sk(fm$gamma), ku(fm$heavy), sk(fm$positive_stable)))
ps <- .ss_rposstable(2e5, 0.7); ok(max(abs(sapply(c(0.5, 1, 2), function(s) mean(exp(-s * ps)) - exp(-s^0.7)))) < 0.005 && abs(var(log(ps)) - (1 / 0.49 - 1) * pi^2 / 6) < 0.08,
   "positive stable draw: Laplace transform exp(-s^alpha) and Var(log S) = (1 / alpha^2 - 1) pi^2 / 6")
T6 <- sim("t_frail", n = 3000, fam_share = 0.5, fam_structure = "sibpair", h2_bg = 0.5, frailty_misfit = "two_point", m_bg = 400, m_null = 20, n_causal = 0, reps_per_block = 1)
e <- ss_pheno(T6$ds, "tte", 1); i1 <- seq(1, 1500, 2)
ok(!length(T6$valid) && abs(mean(e$event) - 0.18) <= 1.5 / 3000 && T6$ds$samples$fid[1] == T6$ds$samples$fid[2] && cor(e$event[i1], e$event[i1 + 1]) > 0.04,
   sprintf("frailty_misfit two_point in a cell with sibs: valid, event rate as asked, sibs' events still correlated (%.3f)", cor(e$event[i1], e$event[i1 + 1])))
unlink(T6$dir, recursive = TRUE)
# visit_detection: the same cell with exact times and with visits (no jitter draws nothing, so the exact times are the same)
V0 <- sim("t_v0", m_bg = 30, m_null = 30, event_rate = 0.3); V3 <- sim("t_v3", m_bg = 30, m_null = 30, event_rate = 0.3, visit_detection = "3mo")
V6 <- sim("t_v6", m_bg = 30, m_null = 30, event_rate = 0.3, visit_detection = "6mo", .args = list(delayed_entry = 0.3)); Vj <- sim("t_vj", m_bg = 30, m_null = 30, event_rate = 0.3, visit_detection = "3mo_jitter")
p0 <- fread(file.path(V0$dir, "pheno.tsv.gz")); p3 <- fread(file.path(V3$dir, "pheno.tsv.gz")); p6 <- fread(file.path(V6$dir, "pheno.tsv.gz")); pj <- fread(file.path(Vj$dir, "pheno.tsv.gz"))
ev <- p0$tte_event__r001 == 1; D3 <- 3 / 48; gap <- p3$tte_time__r001 - p3$tte_left__r001; k3 <- p3$tte_time__r001[ev] / D3
ok(!length(V3$valid) && !"tte_left__r001" %in% names(p0) && all(c("tte_left__r001", "tte_left__r002") %in% names(p3)) && identical(p0$tte_event__r001, p3$tte_event__r001) &&
   all(p3$tte_left__r001[ev] < p0$tte_time__r001[ev] + 1e-6 & p0$tte_time__r001[ev] <= p3$tte_time__r001[ev] + 1e-6) && identical(p3$tte_time__r001[!ev], p0$tte_time__r001[!ev]) && all(gap[!ev] == 0),
   "visit_detection 3mo: same events; each exact event time lies in (tte_left, tte_time]; censored times unchanged with tte_left = tte_time")
ok(mean(abs(k3 - round(k3)) < 1e-4) > 0.9 && all(gap[ev] <= D3 + 1e-6) && mean(abs(gap[ev] - D3) < 1e-4) > 0.9 && ss_read_kv(file.path(V3$dir, "dataset.meta.tsv"))$sim.pheno_extra_columns == "tte_left",
   sprintf("visit_detection 3mo: %.0f %% of events found on a 3-month visit (the rest at the last contact), the interval is one visit apart; recorded in the meta", 100 * mean(abs(k3 - round(k3)) < 1e-4)))
e6 <- p6$tte_event__r001 == 1; g6 <- (p6$tte_time__r001 - p6$tte_left__r001)[e6]
ok(!length(V6$valid) && all(p6$tte_left__r001 >= p6$tte_entry__r001) && all(p6$tte_time__r001 > p6$tte_entry__r001) && mean(abs(g6 - 6 / 48) < 1e-4) > 0.85 && all(g6 <= 6 / 48 + 1e-6) &&
   ss_read_kv(file.path(V6$dir, "dataset.meta.tsv"))$sim.pheno_extra_columns == "tte_entry,tte_left", "visit_detection 6mo with delayed entry: visits counted from entry, 6-month intervals, both extra columns recorded")
gj <- (pj$tte_time__r001 - pj$tte_left__r001)[pj$tte_event__r001 == 1]
ok(!length(Vj$valid) && all(gj > 0) && all(gj <= 1.5 * D3 + 1e-6) && sd(gj) > 0.1 * D3 && abs(median(gj) - D3) < 0.25 * D3, sprintf("visit_detection 3mo_jitter: intervals vary (SD %.3f of a 3-month step), at most 1.5 steps", sd(gj) / D3))
unlink(c(V0$dir, V3$dir, V6$dir, Vj$dir), recursive = TRUE)
T4 <- sim("t_entry", m_bg = 30, m_null = 30, event_rate = 0.3, .args = list(delayed_entry = 0.4)); p4 <- fread(file.path(T4$dir, "pheno.tsv.gz"))
ok(!length(T4$valid) && all(c("tte_entry__r001", "tte_entry__r002") %in% names(p4)) && all(p4$tte_time__r001 > p4$tte_entry__r001) && abs(mean(p4$tte_entry__r001 > 0) - 0.4) < 0.04 && abs(mean(p4$tte_event__r001) - 0.3) <= 1.5 / nrow(p4),
   "delayed_entry 0.4: tte_entry columns, entry before the exit time for everyone, event rate as asked; still a valid dataset")
ok(ss_read_kv(file.path(T4$dir, "dataset.meta.tsv"))$sim.pheno_extra_columns == "tte_entry", "delayed entry is recorded in dataset.meta.tsv"); unlink(T4$dir, recursive = TRUE)
T5 <- sim("t_prev", prevalence = 0.01, event_rate = 0.05, mrd_zero_share = 0.9, quant_shape = "heavy", m_bg = 30, m_null = 30, n = 2000)
ok(!length(T5$valid) && sum(ss_pheno(T5$ds, "binary", 1)$y) == 20 && abs(sum(ss_pheno(T5$ds, "tte", 1)$event) - 100) <= 1 && abs(mean(ss_pheno(T5$ds, "mrd", 1)$y < 0.01) - 0.9) < 1e-3, "rare steps: prevalence 0.01 gives 20 cases of 2,000, event rate 0.05 gives 100 events, mrd zero share 0.90")
unlink(T5$dir, recursive = TRUE)

# --- determinism, seeds, chunking, checkpoints ---
R1 <- sim("r1", la_error = 0.02, dosage_noise = 0.05, m_bg = 200, m_null = 150); m1 <- md5(R1$dir)
R2 <- sim("r2", la_error = 0.02, dosage_noise = 0.05, m_bg = 200, m_null = 150); ok(identical(unname(m1), unname(md5(R2$dir))), "determinism: the same grid row and block give the same bytes in every file")
R3 <- sim("r3", la_error = 0.02, dosage_noise = 0.05, m_bg = 200, m_null = 150, .args = list(chunk_variants = 37L)); m3 <- md5(R3$dir)
pc <- c("iid", "fid", "pid", "mid", "sex", "group", "fam_type", "q_1", "q_2", "q_3", "x1", "x2")
ok(!length(R3$valid) && identical(R3$ds$samples[, ..pc], R1$ds$samples[, ..pc]) && identical(m1[c("kinship.tsv", "truth.tsv")], m3[c("kinship.tsv", "truth.tsv")]) && m1[["hap_true.bin"]] != m3[["hap_true.bin"]] &&
   ss_read_kv(file.path(R3$dir, "dataset.meta.tsv"))$sim.chunk_variants == "37", "another chunk_variants: a valid dataset with the same people and other genotype draws; the value is recorded")
R4 <- sim("r4", .block = 2L, la_error = 0.02, dosage_noise = 0.05, m_bg = 200, m_null = 150); R5 <- sim("r5", .i = 2L, la_error = 0.02, dosage_noise = 0.05, m_bg = 200, m_null = 150)
ok(m1[["hap_true.bin"]] != md5(R4$dir)[["hap_true.bin"]] && m1[["hap_true.bin"]] != md5(R5$dir)[["hap_true.bin"]] && m1[["pheno.tsv.gz"]] != md5(R4$dir)[["pheno.tsv.gz"]] && R4$ds$seed != R1$ds$seed && R5$ds$seed != R1$ds$seed && R5$ds$cell_id == "c00002",
   "another block or another cell gives another seed and other data")
ok(R1$ds$seed == ss_seed(20261216, 1, 1, 1) && as.integer(ss_read_kv(file.path(R1$dir, "dataset.meta.tsv"))$sim.seed_pheno) == ss_seed(20261216, 1, 1, 2), "seeds are ss_seed(run seed, cell number, block, stream 1 / 2)")
t_before <- file.mtime(file.path(R1$dir, "hap_true.bin")); Sys.sleep(1.1); suppressMessages(ss_simulate_block(cell(1, la_error = 0.02, dosage_noise = 0.05, m_bg = 200, m_null = 150), 1L, R1$dir))
ok(identical(file.mtime(file.path(R1$dir, "hap_true.bin")), t_before), "a finished dataset is not simulated again")
suppressMessages(ss_simulate_block(cell(1, la_error = 0.02, dosage_noise = 0.05, m_bg = 200, m_null = 150), 1L, R1$dir, marginal_n = 3000, force = TRUE)); ok(file.mtime(file.path(R1$dir, "hap_true.bin")) > t_before && identical(unname(md5(R1$dir)), unname(m1)), "force = TRUE simulates it again, to the same bytes")
ok(throws(ss_simulate_block(cell(1), 4L, file.path(tmp, "x1"))) && throws(ss_simulate_block(cell(1, h2_bg = 0.3, m_bg = 0), 1L, file.path(tmp, "x2"))) && throws(ss_simulate_block(list(cell_id = "c00001"), 1L, file.path(tmp, "x3"))),
   "stops on a block beyond n_blocks, on h2_bg > 0 without background variants, on a cell without the grid columns")
unlink(c(R2$dir, R3$dir, R4$dir, R5$dir), recursive = TRUE)

# --- the command line ---
rs <- file.path(R.home("bin"), "Rscript"); cli <- file.path(SS_ROOT, "sim", "simulate_block.R"); cli2 <- file.path(SS_ROOT, "sim", "simulate_cell.R"); gf <- file.path(tmp, "grid_1.tsv")
cell(1, la_error = 0.02, dosage_noise = 0.05, m_bg = 200, m_null = 150) -> .c
run <- function(script, a) suppressWarnings(system2(rs, c(script, a), stdout = FALSE, stderr = FALSE))
ok(run(cli, "--help") == 0 && run(cli2, "--help") == 0, "--help exits 0 (simulate_block.R and simulate_cell.R)")
ok(run(cli, c("--grid", gf, "--cell_id", "c00001")) != 0 && run(cli, c("--grid", gf, "--cell_id", "c00009", "--block", "1", "--out_dir", file.path(tmp, "z"))) != 0 &&
   run(cli, c("--grid", gf, "--cell_id", "c00001", "--block", "1", "--out_dir", file.path(tmp, "z"), "--nonsense", "1")) != 0 && run(cli, c("--grid", gf, "--cell_id", "c00001", "--block", "1")) != 0 && !dir.exists(file.path(tmp, "z")),
   "the command line fails on a missing option, an unknown cell, an unknown option, no output folder")
ok(run(cli2, c("--grid", gf, "--cell", "c00001", "--rep-block", "1", "--out", file.path(tmp, "cli"), "--marginal_n", "3000")) == 0 && identical(unname(md5(file.path(tmp, "cli"))), unname(m1)), "simulate_cell.R --cell --rep-block --out writes the same bytes as the function")
ok(run(cli, c("--grid", gf, "--cell_id", "c00001", "--block", "2", "--run_dir", file.path(tmp, "run"), "--marginal_n", "3000")) == 0 && file.exists(file.path(ss_data_dir(file.path(tmp, "run"), "c00001", 2), "_DONE")), "--run_dir writes to <run>/data/<cell_id>/b<BBB>")
ct <- system2(rs, c(file.path(SS_ROOT, "tests", "contract_test.R"), "--dataset", paste(file.path(tmp, "cli"), ss_data_dir(file.path(tmp, "run"), "c00001", 2), sep = ",")), stdout = TRUE, stderr = FALSE)
ok(any(grepl("^2 passed, 0 failed", ct)), "tests/contract_test.R --dataset passes on the simulator's datasets")

cat(sprintf("\n%d passed, %d failed\n", npass, nfail))
quit(status = if (nfail) 1L else 0L)
