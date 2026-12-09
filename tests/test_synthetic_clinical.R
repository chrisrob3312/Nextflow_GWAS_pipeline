#!/usr/bin/env Rscript
# Checks for bin/make_synthetic_clinical.R (needs data.table, optparse, survival; Matrix for the
# non-positive-definite family; jsonlite only for the params.json checks, which print "skip" without it, since
# the gwas-r env does not list jsonlite). Prints "ok <what>" or "FAIL <what>" per check, then "passed N, failed M", and
# exits 1 if any failed. Run by tests/test_chassis.sh:  Rscript tests/test_synthetic_clinical.R <repo>
args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) > 0) args[1] else ".")
suppressPackageStartupMessages({ library(data.table); library(survival) })
GEN <- file.path(repo, "bin", "make_synthetic_clinical.R")

passed <- 0L; failed <- 0L
check <- function(what, cond) {
    if (isTRUE(cond)) { cat("ok  ", what, "\n"); passed <<- passed + 1L } else { cat("FAIL", what, "\n"); failed <<- failed + 1L }
}
skipped <- 0L
has_json <- requireNamespace("jsonlite", quietly = TRUE)
check_json <- function(what, cond) {     # cond is evaluated only when jsonlite is there (lazy argument)
    if (!has_json) { cat("skip", what, "(jsonlite not installed)\n"); skipped <<- skipped + 1L; return(invisible()) }
    check(what, cond)
}
run <- function(..., env = character(0)) {
    out <- suppressWarnings(system2("Rscript", c(shQuote(GEN), vapply(c(...), shQuote, "")), stdout = TRUE, stderr = TRUE, env = env))
    list(rc = if (is.null(attr(out, "status"))) 0L else attr(out, "status"), out = paste(out, collapse = "\n"))
}
read_counts <- function(f) fread(f, skip = "GRAFANC_GROUP", sep = "\t", colClasses = list(character = "GRAFANC_GROUP"))
within_se <- function(p_hat, p, n, k = 3) abs(p_hat - p) <= k * sqrt(p * (1 - p) / n)

d <- tempfile("synth_"); dir.create(d)
set.seed(7)

# --- toy cohort: 2,000 IDs, 3 groups, families, one -inf row, one block that is not positive definite ----------
n <- 2000
ids <- sprintf("S%04d", seq_len(n))
grp <- rep(c("AFR", "EUR", "Latin American 1"), each = ceiling(n / 3))[seq_len(n)]     # blocks: the families sit within a group
fwrite(data.table(sample = ids, graf_anc = grp, anc_group_id = "000", n_anc_snps = 242668), file.path(d, "strata.tsv"), sep = "\t")
fwrite(data.table(V1 = ids, V2 = ids, V3 = 0, V4 = 0, V5 = 1, V6 = -9), file.path(d, "toy.fam"), sep = "\t", col.names = FALSE)
kin <- list()
# 200 sibling pairs (0.25), 60 trios of first cousins (0.0625 among all three), within a group
fam_ids <- ids[1:400]; for (i in seq(1, 400, 2)) kin[[length(kin) + 1]] <- data.table(IID1 = fam_ids[i], IID2 = fam_ids[i + 1], KINSHIP = "0.25")
tri <- ids[401:580]; for (i in seq(1, 180, 3)) kin[[length(kin) + 1]] <- data.table(IID1 = tri[c(i, i, i + 1)], IID2 = tri[c(i + 1, i + 2, i + 2)], KINSHIP = "0.0625")
# distant pairs below the threshold (count in N_eff, not in the polygenic background)
kin[[length(kin) + 1]] <- data.table(IID1 = ids[601:700], IID2 = ids[701:800], KINSHIP = "0.02")
# not positive definite: a "twin" of both of two unrelated people
kin[[length(kin) + 1]] <- data.table(IID1 = ids[c(900, 900, 901)], IID2 = ids[c(901, 902, 902)], KINSHIP = c("0.5", "0.5", "0"))
kin[[length(kin) + 1]] <- data.table(IID1 = ids[950], IID2 = ids[951], KINSHIP = "-inf")
kin[[length(kin) + 1]] <- data.table(IID1 = "NOT_IN_COHORT", IID2 = ids[1], KINSHIP = "0.3")
kt <- rbindlist(kin)
fwrite(cbind(data.table(`#FID1` = kt$IID1), kt[, .(IID1)], data.table(FID2 = kt$IID2), kt[, .(IID2)], data.table(NSNP = 1000, HETHET = 0.1, IBS0 = 0.01), kt[, .(KINSHIP)]),
       file.path(d, "toy.kin0"), sep = "\t")
p <- function(...) file.path(d, ...)

# --- the main run ------------------------------------------------------------------------------------------------
r <- run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--kinship", p("toy.kin0"), "--seed", "20261209", "--out", p("a", "run"))
check("main run exits 0", r$rc == 0)
if (r$rc != 0) cat(r$out, "\n")
outs <- c("phenotypes.tsv", "covariates.tsv", "handoff_phenotypes.tsv", "handoff_covariates.txt", "counts_by_group.tsv", "params.json", "README.txt")
check("all seven outputs written", all(file.exists(p("a", paste0("run.", outs)))))
check("no temporary file left", length(list.files(p("a"), pattern = "\\.tmp")) == 0)
ph <- fread(p("a", "run.phenotypes.tsv")); cv <- fread(p("a", "run.covariates.tsv")); prm <- if (has_json) jsonlite::fromJSON(p("a", "run.params.json")) else NULL
check("phenotypes header as documented", identical(names(ph), c("FID", "IID", "OS_TIME", "OS_EVENT", "EFS_TIME", "EFS_EVENT", "EFS_TYPE", "RELAPSE_TIME",
                                                              "RELAPSE_EVENT", "MRD_PCT", "MRD_BELOW_LOD", "MRD_POS", "QT")))
check("covariates header as documented", identical(names(cv), c("IID", "sex", "age_at_diagnosis", "study", "enrolment_period", "GRAFANC_GROUP")))
check("rows in --samples order", identical(ph$IID, ids) && identical(cv$IID, ids))
check("README says SYNTHETIC - NOT CLINICAL DATA, with the seed and the commit",
      readLines(p("a", "run.README.txt"))[1] == "SYNTHETIC - NOT CLINICAL DATA" && any(grepl("^seed: 20261209$", readLines(p("a", "run.README.txt")))) &&
      any(grepl("^commit: [0-9a-f]{40}|^commit: unknown", readLines(p("a", "run.README.txt")))))
check_json("params.json says SYNTHETIC - NOT CLINICAL DATA, with the seed and the commit",
      prm$banner == "SYNTHETIC - NOT CLINICAL DATA" && prm$seed == 20261209 && nzchar(prm$commit))
check("counts table starts with the SYNTHETIC banner", readLines(p("a", "run.counts_by_group.tsv"), 1) == "# SYNTHETIC - NOT CLINICAL DATA")

# realised rates within 3 SE of the targets
for (t in list(c("OS_EVENT", 0.10), c("RELAPSE_EVENT", 0.16), c("MRD_POS", 0.26))) {
    ph_hat <- mean(ph[[t[1]]]); tg <- as.numeric(t[2])
    check(sprintf("%s share %.4f within 3 SE of %.2f", t[1], ph_hat, tg), within_se(ph_hat, tg, n))
}
check(sprintf("death in remission (first event) %.4f within 3 SE of 0.02", mean(ph$EFS_TYPE == "death_in_remission")),
      within_se(mean(ph$EFS_TYPE == "death_in_remission"), 0.02, n))
check(sprintf("second malignancy (first event) %.4f within 3 SE of 0.01", mean(ph$EFS_TYPE == "second_malignancy")),
      within_se(mean(ph$EFS_TYPE == "second_malignancy"), 0.01, n))
check(sprintf("EFS share %.4f within 3 SE of about 0.19", mean(ph$EFS_EVENT)), within_se(mean(ph$EFS_EVENT), 0.19, n))
check_json("the calibration population hits the targets (|diff| < 0.001; D = death in remission as the first event)",
      abs(prm$calibration_population_shares$R - 0.16) < 1e-3 && abs(prm$calibration_population_shares$OS - 0.10) < 1e-3 &&
      abs(prm$calibration_population_shares$D - 0.02) < 1e-3 && abs(prm$calibration_population_shares$S - 0.01) < 1e-3)

# MRD
check("MRD_BELOW_LOD = 1 - MRD_POS", all(ph$MRD_BELOW_LOD == 1 - ph$MRD_POS))
check("MRD positives: 0.01 <= MRD_PCT <= 100", all(ph$MRD_PCT[ph$MRD_POS == 1] >= 0.01 & ph$MRD_PCT[ph$MRD_POS == 1] <= 100))
check("MRD negatives: MRD_PCT < 0.01", all(ph$MRD_PCT[ph$MRD_POS == 0] < 0.01))
lp <- log10(ph$MRD_PCT[ph$MRD_POS == 1])
check(sprintf("MRD positives: log10 mean %.2f near -1, most between 0.01 and 1 %% (%.2f)", mean(lp), mean(lp < 0)),
      abs(mean(lp) + 0.95) < 0.2 && mean(lp < 0) > 0.75)

# event coherence
check("EFS share >= relapse share", mean(ph$EFS_EVENT) >= mean(ph$RELAPSE_EVENT))
check("EFS_TIME <= RELAPSE_TIME for everyone (and where relapsed)", all(ph$EFS_TIME <= ph$RELAPSE_TIME) && all(ph[RELAPSE_EVENT == 1, EFS_TIME <= RELAPSE_TIME]))
check("EFS_TYPE relapse <=> first event is the relapse (same time)", all(ph[EFS_TYPE == "relapse", RELAPSE_EVENT == 1 & EFS_TIME == RELAPSE_TIME]))
check("EFS_TYPE none <=> EFS_EVENT 0", all((ph$EFS_TYPE == "none") == (ph$EFS_EVENT == 0)))
check("every death is, or follows, an EFS event", all(ph[OS_EVENT == 1, EFS_EVENT == 1]))
check("every death after relapse has OS_TIME > RELAPSE_TIME", all(ph[OS_EVENT == 1 & RELAPSE_EVENT == 1, OS_TIME > RELAPSE_TIME]))
check("a death without relapse is a death in remission (OS_TIME = RELAPSE_TIME, censored there)",
      all(ph[OS_EVENT == 1 & RELAPSE_EVENT == 0, OS_TIME == RELAPSE_TIME]))
sh_after <- mean(ph[OS_EVENT == 1, RELAPSE_EVENT == 1])
check(sprintf("most deaths come after relapse (%.2f; expected about 0.8)", sh_after), sh_after > 0.65)
check("all times after eoi_day 29 and within 10 years", all(ph$OS_TIME > 29 & ph$OS_TIME <= 10 * 365.25 + 0.01))
check("follow-up (censoring) 2-10 years", all(ph[OS_EVENT == 0, OS_TIME >= 2 * 365.25 - 0.01]))
# follow-up ends at the data freeze (default 2026-12-01): a diagnosis in period P (from year y0) is followed at most
# (freeze - y0) years; REDIAL diagnoses stop 2 years (--fu-min) before the freeze
freeze <- 2026 + 334 / 365.25
y0 <- as.integer(substr(cv$enrolment_period, 1, 4))
check("nobody is followed past the data freeze (follow-up <= freeze - first year of the enrolment period)",
      all(ph$OS_TIME / 365.25 <= freeze - y0 + 1e-6) && any(cv$enrolment_period == "2020+"))
check("COG_AALL0232_0331 diagnoses end with its enrolment (2011-01): none in 2015 or later", !any(cv[study == "COG_AALL0232_0331", enrolment_period %in% c("2015-2019", "2020+")]))
check_json("REDIAL diagnoses drawn up to 2 years before the freeze", abs(prm$diagnosis_windows$REDIAL$to - (freeze - 2)) < 0.01 && prm$follow_up_cut_at_freeze > 0)

# MRD raises relapse
fit <- coxph(Surv(RELAPSE_TIME, RELAPSE_EVENT) ~ MRD_POS, data = ph)
hr <- exp(coef(fit)); check(sprintf("MRD positive raises relapse (HR %.2f, h2-poly 0.2: attenuated by the frailty, > 2)", hr), hr > 2 && hr < 4)
r0 <- run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--seed", "11", "--h2-poly", "0", "--out", p("h0", "run"))
ph0 <- fread(p("h0", "run.phenotypes.tsv"))
f0 <- coxph(Surv(RELAPSE_TIME, RELAPSE_EVENT) ~ MRD_POS, data = ph0)
check(sprintf("--h2-poly 0: coxph HR %.2f within 3 SE of 3 (log scale)", exp(coef(f0))), abs(coef(f0) - log(3)) <= 3 * sqrt(vcov(f0)[1, 1]))

# kinship: -inf reported, pair outside the cohort ignored, non-PD block fixed and logged
check("-inf reported on the console", grepl("WARNING: 1 kinship row\\(s\\) with a KINSHIP that is not a finite number \\(-inf\\)", r$out))
check("-inf recorded in the README", any(grepl("non-finite KINSHIP.*: 1$", readLines(p("a", "run.README.txt")))))
check_json("-inf recorded in params.json", prm$kinship$nonfinite_rows == 1)
check("a kinship row naming a sample outside --samples: reported and ignored", grepl("1 kinship row\\(s\\) name a sample not in --samples", r$out))
check("the non-positive-definite family is fixed with nearPD and logged", grepl("nearest PD used", r$out))
check_json("the nearPD fix is recorded in params.json", length(prm$notes) >= 1 && any(grepl("nearest PD", prm$notes)))

# N_eff and pairs
ct <- read_counts(p("a", "run.counts_by_group.tsv"))
check("counts rows: 3 groups + OVERALL", identical(ct$GRAFANC_GROUP, c("AFR", "EUR", "Latin American 1", "OVERALL")))
ov <- ct[GRAFANC_GROUP == "OVERALL"]
kk <- copy(kt)[IID1 %in% ids & IID2 %in% ids][, k := suppressWarnings(as.numeric(KINSHIP))][!is.finite(k), k := 0]
check("OVERALL N_EFF < N with relatives", ov$N_EFF < ov$N)
check(sprintf("OVERALL N_EFF %.1f = N^2 / (N + 4 sum kin+)", ov$N_EFF), abs(ov$N_EFF - n^2 / (n + 4 * sum(pmax(kk$k, 0)))) < 0.1)
check("OVERALL pairs >= 0.0442 and >= 0.177", ov$N_PAIRS_KIN_0442 == sum(kk$k >= 0.0442) && ov$N_PAIRS_KIN_177 == sum(kk$k >= 0.177))
check("each group's N_EFF <= N, and below N where it has relatives (AFR holds the families)", all(ct$N_EFF <= ct$N) &&
      ct[GRAFANC_GROUP == "AFR", N_PAIRS_KIN_0442 > 0 & N_EFF < N] && all(ct[N_PAIRS_KIN_0442 > 0, N_EFF < N]))
afr <- ids[grp == "AFR"]; ka <- kk[IID1 %in% afr & IID2 %in% afr]
check(sprintf("AFR N_EFF %.1f = N^2 / (N + 4 sum kin+) within the group", ct[GRAFANC_GROUP == "AFR", N_EFF]),
      abs(ct[GRAFANC_GROUP == "AFR", N_EFF] - length(afr)^2 / (length(afr) + 4 * sum(pmax(ka$k, 0)))) < 0.1)
check("pairs across groups are reported", grepl("pair\\(s\\) join two different groups", r$out))
check("OVERALL events match the phenotype file", ov$OS_EVENTS == sum(ph$OS_EVENT) && ov$RELAPSE_EVENTS == sum(ph$RELAPSE_EVENT) &&
      ov$EFS_EVENTS == sum(ph$EFS_EVENT) && ov$MRD_POS == sum(ph$MRD_POS))
check("expected false positives = n_tests * alpha", ov$`EXP_FP_1e-04` == 100 && ov$`EXP_FP_1e-05` == 10 && ov$`EXP_FP_1e-06` == 1)

# handoff layout
ho <- fread(p("a", "run.handoff_phenotypes.tsv"))
check("handoff layout: contract columns, sample_id == IID", all(c("FID", "IID", "sample_id", "mrd", "mrd_level", "eoi_day", "efs_time", "efs_event", "os_time",
                                                                   "os_event", "protocol", "study_group", "sex", "age_at_diagnosis", "wbc_dx_log10", "cyto_risk") %in% names(ho)) &&
      all(ho$sample_id == ho$IID))
check("handoff mrd_level 1 <=> MRD negative, 2-4 by level", all((ho$mrd_level == 1) == (ph$MRD_POS == 0)) &&
      all(ho$mrd_level[ph$MRD_PCT >= 1] == 4) && all(ho$mrd_level[ph$MRD_PCT >= 0.1 & ph$MRD_PCT < 1] == 3))
check("handoff eoi_day is the protocol day (SJ_TXV 46, the others 29), and every time is after it",
      all(ho[study_group == "SJ_TXV", eoi_day == 46]) && all(ho[study_group != "SJ_TXV", eoi_day == 29]) &&
      all(ho$os_time > ho$eoi_day & ho$efs_time > ho$eoi_day))
check("handoff_covariates.txt lists the contract covariates", identical(readLines(p("a", "run.handoff_covariates.txt")), c("sex", "age_at_diagnosis", "wbc_dx_log10", "cyto_risk")))
check("sex coded 1/2, about half female", all(cv$sex %in% 1:2) && within_se(mean(cv$sex == 2), 0.5, n))
check(sprintf("age 1-18, right-skewed (median %.1f, mode band 2-5 the largest 3-year band)", median(cv$age_at_diagnosis)),
      all(cv$age_at_diagnosis >= 1 & cv$age_at_diagnosis < 18) && median(cv$age_at_diagnosis) < mean(cv$age_at_diagnosis) &&
      which.max(table(cut(cv$age_at_diagnosis, c(1, 2, 5, 8, 11, 14, 18), right = FALSE))) == 2)
check("study groups are the contract's four", all(cv$study %in% c("COG_P9900", "COG_AALL0232_0331", "SJ_TXV", "REDIAL")))

# determinism
r2 <- run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--kinship", p("toy.kin0"), "--seed", "20261209", "--out", p("b", "run"))
same <- vapply(c("phenotypes.tsv", "covariates.tsv", "handoff_phenotypes.tsv", "counts_by_group.tsv"),
               function(f) unname(tools::md5sum(p("a", paste0("run.", f))) == tools::md5sum(p("b", paste0("run.", f)))), TRUE)
check("same seed, same inputs: identical outputs", r2$rc == 0 && all(same))
r3 <- run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--kinship", p("toy.kin0"), "--seed", "20261210", "--out", p("c", "run"))
check("another seed: different draws", r3$rc == 0 && tools::md5sum(p("a", "run.phenotypes.tsv")) != tools::md5sum(p("c", "run.phenotypes.tsv")))

# a sample without a group, --suppress-small, a group relapse HR
fwrite(data.table(sample = ids[-(1:5)], graf_anc = grp[-(1:5)]), p("strata_missing.tsv"), sep = "\t")
r4 <- run("--samples", p("toy.fam"), "--groups", p("strata_missing.tsv"), "--seed", "3", "--suppress-small", "--out", p("d", "run"))
c4 <- fread(p("d", "run.counts_by_group.tsv"), skip = "GRAFANC_GROUP", sep = "\t", colClasses = "character")
check("samples without a group: reported, group NA, their own row", r4$rc == 0 && grepl("WARNING: 5 sample\\(s\\) have no GrafAnc group", r4$out) &&
      "NA (no group)" %in% c4$GRAFANC_GROUP && sum(is.na(fread(p("d", "run.covariates.tsv"))$GRAFANC_GROUP)) == 5)
check("--suppress-small blanks a count of 1-20 (N = 5) and its N_eff", c4[GRAFANC_GROUP == "NA (no group)", N == "" & N_EFF == "" & OS_EVENTS %in% c("", "0")])
check("--suppress-small keeps large counts", c4[GRAFANC_GROUP == "OVERALL", N == "2000"])
r5 <- run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--seed", "5", "--group-relapse-hr", "Latin American 1=2.5", "--out", p("e", "run"))
ph5 <- fread(p("e", "run.phenotypes.tsv")); cv5 <- fread(p("e", "run.covariates.tsv"))
rl <- tapply(ph5$RELAPSE_EVENT, cv5$GRAFANC_GROUP, mean)
check(sprintf("--group-relapse-hr: Latin American 1 relapses more (%.3f vs %.3f), overall still %.3f", rl[["Latin American 1"]], rl[["AFR"]], mean(ph5$RELAPSE_EVENT)),
      r5$rc == 0 && rl[["Latin American 1"]] > rl[["AFR"]] + 0.05 && within_se(mean(ph5$RELAPSE_EVENT), 0.16, n))

# group-file formats
fwrite(data.table(Sample = c("G1", "G2", "G3", "G4", "G5", "G6"), SNPs = c(242668, 20000, 242668, 242668, 5000, 242668),
                  AncGroupID = c(601, 601, 301, 800, 107, 107)), p("graf.txt"), sep = "\t")
writeLines(c("IID", paste0("G", 1:6)), p("g_ids.tsv"))
r6 <- run("--samples", p("g_ids.tsv"), "--groups", p("graf.txt"), "--seed", "1", "--calib-n", "20000", "--out", p("f", "run"))
g6 <- fread(p("f", "run.covariates.tsv"))$GRAFANC_GROUP
check("GrafAnc output: 601 -> Latin American 1, 601 under 50k SNPs -> AMR, 301 -> EUR, 800 -> Multiracial, under 10k SNPs -> NA, 107 -> African American",
      r6$rc == 0 && identical(g6, c("Latin American 1", "AMR", "EUR", "Multiracial", NA, "African American")))
fwrite(data.table(sample_id = ids, stratum = grp), p("handoff_strata.tsv"), sep = "\t")
r7 <- run("--samples", p("toy.fam"), "--groups", p("handoff_strata.tsv"), "--seed", "1", "--calib-n", "20000", "--out", p("g", "run"))
check("handoff strata.tsv (sample_id, stratum) is read", r7$rc == 0 && grepl("handoff ancestry/strata.tsv", r7$out))

# --mrd-exact and the owner's ranges
rx <- run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--seed", "9", "--mrd-exact", "--calib-n", "20000", "--out", p("x", "run"))
check("--mrd-exact: exactly round(0.26 N) = 520 MRD positives", rx$rc == 0 && sum(fread(p("x", "run.phenotypes.tsv"))$MRD_POS) == 520)
ry <- run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--seed", "9", "--mrd-range", "0.40,0.50", "--relapse-range", "0.30,0.40",
          "--calib-n", "20000", "--out", p("y", "run"))
check("a realised share outside the owner's range is warned about (not refused)", ry$rc == 0 &&
      grepl("WARNING: realised MRD positive share .* outside the owner's range 0.4-0.5", ry$out) && grepl("WARNING: realised relapse share .* outside", ry$out))
check_json("... and recorded in params.json", length(jsonlite::fromJSON(p("y", "run.params.json"))$realised_outside_owner_range) == 2)

# polygenic background: covariance 2 * kinship (sibs 0.25 -> correlation h2 * 0.5, first cousins 0.0625 -> h2 * 0.125)
np <- 3000; nc <- 1000
pid <- c(sprintf("P%05d", seq_len(2 * np)), sprintf("C%05d", seq_len(3 * nc)))
writeLines(c("IID", pid), p("pg_ids.tsv"))
fwrite(data.table(sample = pid, graf_anc = "EUR"), p("pg_strata.tsv"), sep = "\t")
sib <- data.table(IID1 = pid[seq(1, 2 * np, 2)], IID2 = pid[seq(2, 2 * np, 2)], KINSHIP = 0.25)
cz <- pid[2 * np + seq_len(3 * nc)]; i3 <- seq(1, 3 * nc, 3)
cou <- data.table(IID1 = cz[c(i3, i3, i3 + 1)], IID2 = cz[c(i3 + 1, i3 + 2, i3 + 2)], KINSHIP = 0.0625)
fwrite(rbind(sib, cou), p("pg.kin0"), sep = "\t")
rp <- run("--samples", p("pg_ids.tsv"), "--groups", p("pg_strata.tsv"), "--kinship", p("pg.kin0"), "--h2-poly", "0.9", "--seed", "77",
          "--calib-n", "20000", "--out", p("pg", "run"))
qt <- setNames(fread(p("pg", "run.phenotypes.tsv"))$QT, pid)
pair_cor <- function(a, b) cor(c(qt[a], qt[b]), c(qt[b], qt[a]))     # symmetric (pairs are unordered)
r_sib <- pair_cor(sib$IID1, sib$IID2); r_cou <- pair_cor(cou$IID1, cou$IID2)
check(sprintf("polygenic: sib QT correlation %.3f = h2 x 2 x 0.25 = 0.45 (+-0.05)", r_sib), rp$rc == 0 && abs(r_sib - 0.45) < 0.05)
check(sprintf("polygenic: first-cousin QT correlation %.3f = h2 x 2 x 0.0625 = 0.1125 (+-0.05)", r_cou), abs(r_cou - 0.1125) < 0.05)
check(sprintf("polygenic: QT variance %.3f is 1 (+-0.05)", var(qt)), abs(var(qt) - 1) < 0.05)
check("polygenic: no nearPD needed for sibs and cousins (2 x kinship is positive definite)", !grepl("nearest PD used", rp$out))

# all or nothing: no output is half-written, and a failed move puts back what was there
dir.create(p("w1")); dir.create(p("w1", "run.counts_by_group.tsv"))
rw1 <- run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--seed", "1", "--calib-n", "20000", "--out", p("w1", "run"))
check("an output path that is a directory: refused before anything is written",
      rw1$rc == 1 && grepl("an output path is a directory", rw1$out) && identical(list.files(p("w1"), all.files = TRUE, no.. = TRUE), "run.counts_by_group.tsv"))
rw2 <- run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--seed", "1", "--calib-n", "20000", "--out", p("w2", "run"),
           env = "SYNTH_CLINICAL_TEST_FAIL_MOVE=4")
check("a move that fails part-way (4th of 7) in an empty folder: nothing left, no staging folder",
      rw2$rc == 1 && grepl("nothing changed", rw2$out) && length(list.files(p("w2"), all.files = TRUE, no.. = TRUE)) == 0)
dir.create(p("w3")); invisible(file.copy(p("a", paste0("run.", outs)), p("w3")))
md_before <- tools::md5sum(p("w3", paste0("run.", outs)))
rw3 <- run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--seed", "2", "--calib-n", "20000", "--out", p("w3", "run"),
           env = "SYNTH_CLINICAL_TEST_FAIL_MOVE=5")
check("a move that fails part-way over an earlier output: every earlier file put back unchanged, nothing else left",
      rw3$rc == 1 && identical(unname(tools::md5sum(p("w3", paste0("run.", outs)))), unname(md_before)) &&
      setequal(list.files(p("w3"), all.files = TRUE, no.. = TRUE), paste0("run.", outs)))
rw4 <- run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--seed", "2", "--calib-n", "20000", "--out", p("w3", "run"))
check("the same re-run without the failure replaces all seven", rw4$rc == 0 &&
      all(unname(tools::md5sum(p("w3", paste0("run.", c("phenotypes.tsv", "counts_by_group.tsv"))))) != unname(md_before[c(1, 5)])) &&
      setequal(list.files(p("w3"), all.files = TRUE, no.. = TRUE), paste0("run.", outs)))

# refusals: non-zero, a clear message, and nothing written
refused <- function(what, r, pattern, outdir, rc = 1L) {
    check(paste0("refused: ", what), r$rc == rc && grepl(pattern, r$out) && length(list.files(outdir)) == 0)
}
writeLines(c("IID", "X1", "X2", "X1"), p("dup.tsv"))
refused("duplicate IDs in --samples", run("--samples", p("dup.tsv"), "--groups", p("strata.tsv"), "--seed", "1", "--out", p("r1", "run")),
        "ERROR: --samples .* 1 duplicated ID\\(s\\): X1", p("r1"))
fwrite(data.table(id = ids, ancestry = grp), p("weird.tsv"), sep = "\t")
refused("unknown group-file format", run("--samples", p("toy.fam"), "--groups", p("weird.tsv"), "--seed", "1", "--out", p("r2", "run")),
        "unknown group-file format", p("r2"))
fwrite(data.table(sample = c(ids, ids[1]), graf_anc = c(grp, "EUR")), p("dupgrp.tsv"), sep = "\t")
refused("duplicate IDs in --groups", run("--samples", p("toy.fam"), "--groups", p("dupgrp.tsv"), "--seed", "1", "--out", p("r3", "run")),
        "--groups .* duplicated ID", p("r3"))
fwrite(data.table(IID1 = "S0001", IID2 = "S0002", KIN = 0.2), p("badkin.kin0"), sep = "\t")
refused("kinship without a KINSHIP column", run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--kinship", p("badkin.kin0"), "--seed", "1", "--out", p("r4", "run")),
        "needs columns IID1/ID1, IID2/ID2 and KINSHIP", p("r4"))
fwrite(data.table(FID = ids, PHENO = 1), p("noid.tsv"), sep = "\t")
refused("--samples without an ID column", run("--samples", p("noid.tsv"), "--groups", p("strata.tsv"), "--seed", "1", "--out", p("r5", "run")),
        "no IID, sample or sample_id column", p("r5"))
refused("no --seed", run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--out", p("r6", "run")), "--seed is required", p("r6"))
refused("--mode planted (not implemented, exit 2)", run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--seed", "1", "--mode", "planted", "--out", p("r7", "run")),
        "planted is not implemented", p("r7"), rc = 2L)
refused("OS target below the deaths in remission", run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--seed", "1", "--os-events", "0.01", "--out", p("r8", "run")),
        "below the death-in-remission share", p("r8"))
refused("--group-relapse-hr naming a group not in the cohort", run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--seed", "1",
        "--group-relapse-hr", "Latino=2", "--out", p("r9", "run")), "not in the cohort: Latino", p("r9"))
refused("a data freeze before a study's enrolment (+ --fu-min)", run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--seed", "1",
        "--data-freeze", "2003-06-01", "--out", p("r12", "run")), "is before the enrolment start of: .*COG_AALL0232_0331", p("r12"))
refused("a rate outside (0, 1)", run("--samples", p("toy.fam"), "--groups", p("strata.tsv"), "--seed", "1", "--relapse", "1.2", "--out", p("r10", "run")),
        "--relapse must be between 0 and 1", p("r10"))
dir.create(p("r11")); writeLines("keep", p("r11", "run.phenotypes.tsv"))
r11 <- run("--samples", p("dup.tsv"), "--groups", p("strata.tsv"), "--seed", "1", "--out", p("r11", "run"))
check("a refusal leaves an earlier output untouched", r11$rc == 1 && identical(readLines(p("r11", "run.phenotypes.tsv")), "keep"))

unlink(d, recursive = TRUE)
cat(sprintf("passed %d, failed %d, skipped %d\n", passed, failed, skipped))
quit(status = if (failed == 0) 0 else 1)
