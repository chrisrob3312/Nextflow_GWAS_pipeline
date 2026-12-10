#!/usr/bin/env Rscript
# FAKE SAIGE step 1 for tests/test_common_practice.sh (not SAIGE). Takes SAIGE 1.x's --key=value options, refuses
# what SAIGE would refuse here (a phenotype or covariate column missing from --phenoFile, a --plinkFile without its
# .bed/.bim/.fam, an unknown --traitType), records the options in <outputPrefix>.fake_args and writes the two files
# step 2 reads: <outputPrefix>.rda and <outputPrefix>.varianceRatio.txt.
a <- commandArgs(trailingOnly = TRUE)
o <- setNames(sub("^--[^=]+=", "", a), sub("=.*$", "", sub("^--", "", a)))
for (k in c("plinkFile", "phenoFile", "phenoCol", "traitType", "outputPrefix")) if (is.na(o[k])) stop("fake SAIGE step 1: --", k, " missing")
if (!o["traitType"] %in% c("binary", "quantitative")) stop("fake SAIGE step 1: traitType ", o["traitType"])
for (e in c("bed", "bim", "fam")) if (!file.exists(paste0(o["plinkFile"], ".", e))) stop("fake SAIGE step 1: no ", o["plinkFile"], ".", e)
ph <- read.delim(o["phenoFile"], check.names = FALSE)
cols <- c(o["phenoCol"], if (!is.na(o["covarColList"])) strsplit(o["covarColList"], ",")[[1]], o["sampleIDColinphenoFile"])
miss <- setdiff(cols[!is.na(cols)], names(ph))
if (length(miss)) stop("fake SAIGE step 1: columns not in the phenotype file: ", paste(miss, collapse = ","))
writeLines(a, paste0(o["outputPrefix"], ".fake_args"))
fake_model <- list(n = nrow(ph), trait = o["phenoCol"]); save(fake_model, file = paste0(o["outputPrefix"], ".rda"))
writeLines(c("1\tnull\t1", "1.02\tnull\t2"), paste0(o["outputPrefix"], ".varianceRatio.txt"))
cat("fake SAIGE step 1: null model on", nrow(ph), "samples\n")
