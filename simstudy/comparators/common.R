# simstudy/comparators/common.R: what every comparator wrapper shares (INTERFACES.md section 3.3, "Comparators")
# ============================================================================
# A comparator file (comparators/<name>.R, function ss_cmp_<name>(ds, trait, mode, args)) is four small parts:
#   1. an availability probe   ss_cmp_probe("<name>")  program / package, version, capabilities; run once per process
#   2. the tool's inputs       cmp_plink(), cmp_pgen_dosage(), cmp_bgen(), cmp_vcf_phased(), cmp_msp(), cmp_tractor_files(),
#                              cmp_grm_gcta(), cmp_grm_saige(): written ONCE per dataset and shared between tools
#   3. the command line        built from documented options only; cmp_exec() runs it, keeps the log, fails loudly
#   4. a parser                cmp_parse_<name>(file, ...): the tool's table -> the standard columns (unit-tested on
#                              canned output in tests/cmp/test_parsers.R)
# and cmp_by_stratum() runs the four once per ancestry group (pooling = strat) or once on everyone (pooling = mega).
# Nothing here reads a settings file. A missing program is never an error: the wrapper returns
# ss_status("not_installed", why) and the runner records it.
#
# Conventions of the files written for the tools
#   FID = IID = samples.tsv iid. REF = G, ALT = A (INTERFACES.md section 1); the effect is always reported for ALT.
#   .bim column 5 (A1) = A (ALT), column 6 (A2) = G (REF): PLINK 1 counts A1, so every tool counts ALT.
#   Covariates = ss_covariates(ds): the dataset's covariates + qhat_2..qhat_K, with the columns that are constant or
#   collinear among the analysed people dropped (a single-background stratum has constant ancestry proportions).
# ============================================================================
SS_CMP_COMMON <- TRUE
if (!exists(".ss_cmp_state", envir = globalenv())) assign(".ss_cmp_state", new.env(), envir = globalenv())
if (!exists("write_plink_bed", mode = "function")) sys.source(file.path(SS_REPO, "bin", "spagrm.R"), envir = globalenv())   # write_plink_bed()

# --- running a program ------------------------------------------------------------------------------------------------
# cmp_exec(prog, argv, log): run it with stdout + stderr in `log`; a non-zero exit stops with the log's last lines (the
# runner turns that into status failed:<message>). Returns the wall seconds.
cmp_exec <- function(prog, argv, log, what = basename(prog), env = character(0)) {
    t0 <- proc.time()[["elapsed"]]
    st <- suppressWarnings(system2(prog, shQuote(as.character(argv)), stdout = log, stderr = log, env = env))
    if (!identical(as.integer(st), 0L)) {
        # the status column keeps 200 characters (ss_failed): lines that name an error go first, then the log's tail,
        # so a program that prints progress before its error still says why it stopped
        lg <- if (file.exists(log)) trimws(readLines(log, warn = FALSE)) else character(0); lg <- lg[nzchar(lg)]
        err <- grep("error|fail|cannot|can't|invalid|not converge", lg, value = TRUE, ignore.case = TRUE)
        tail_txt <- if (length(lg)) paste(unique(c(utils::head(err, 2), utils::tail(lg, 4))), collapse = " | ") else "no log"
        ss_stop(what, " exited with status ", st, ": ", tail_txt)
    }
    proc.time()[["elapsed"]] - t0
}
cmp_capture <- function(prog, argv = character(0)) suppressWarnings(tryCatch(system2(prog, shQuote(argv), stdout = TRUE, stderr = TRUE), error = function(e) character(0)))
cmp_need_file <- function(f, what) { if (!file.exists(f) || file.size(f) == 0) ss_stop(what, " wrote no ", basename(f)); f }
# what a registry / caller argument looks like after ss_kv(): "TRUE", TRUE, 1 -> TRUE
cmp_flag <- function(x, default = FALSE) { if (is.null(x)) return(default); if (is.logical(x)) return(isTRUE(x)); toupper(as.character(x)) %in% c("TRUE", "T", "1", "YES") }
cmp_num <- function(x, default) if (is.null(x)) default else as.numeric(x)

# --- probes -----------------------------------------------------------------------------------------------------------
# ss_cmp_probe(name): list(tool, status = installed | not_installed, version, path, detail). `detail` holds what was
# detected (e.g. "t2e=yes" for a REGENIE that has --t2e) or what is missing. Cached: one probe per process ("per job").
# ss_cmp_probe_table(): every comparator + MR-MEGA, for the run record (<run>/record/software.tsv has the registry's
# requirements; this table adds versions and capabilities).
.cmp_probe_fns <- list()
cmp_register_probe <- function(name, fn) { e <- get(".ss_cmp_state", envir = globalenv()); p <- e$probe_fns %||% list(); p[[name]] <- fn; e$probe_fns <- p; invisible(NULL) }
cmp_probe_result <- function(tool, path = NA_character_, version = NA_character_, detail = "", installed = !is.na(path))
    list(tool = tool, status = if (isTRUE(installed)) "installed" else "not_installed", version = as.character(version)[1], path = as.character(path)[1], detail = detail)
ss_cmp_probe <- function(name, refresh = FALSE) {
    e <- get(".ss_cmp_state", envir = globalenv())
    if (!refresh && !is.null(e$probes[[name]])) return(e$probes[[name]])
    fn <- e$probe_fns[[name]]
    if (is.null(fn)) { f <- file.path(SS_ROOT, "comparators", paste0(name, ".R")); if (file.exists(f)) sys.source(f, envir = globalenv()); fn <- e$probe_fns[[name]] }
    if (is.null(fn)) ss_stop("no probe is registered for '", name, "'")
    r <- tryCatch(fn(), error = function(err) cmp_probe_result(name, detail = paste0("probe error: ", conditionMessage(err)), installed = FALSE))
    if (is.null(e$probes)) e$probes <- list()
    e$probes[[name]] <- r
    r
}
SS_CMP_NAMES <- c("regenie", "saige", "gate", "spacox", "gwasurvivr", "plink2", "genesis", "gmmat", "fastgwa", "bolt", "tractor", "tractormix", "felix")
ss_cmp_probe_table <- function(names = c(SS_CMP_NAMES, "mrmega"), refresh = FALSE) {
    if (!exists("ss_meta_mrmega", mode = "function") && "mrmega" %in% names) sys.source(file.path(SS_ROOT, "meta", "meta_methods.R"), envir = globalenv())
    data.table::rbindlist(lapply(names, function(n) data.table::as.data.table(ss_cmp_probe(n, refresh))))
}
cmp_pkg_probe <- function(tool, pkg, detail = "") if (ss_has_pkg(pkg)) cmp_probe_result(tool, path = find.package(pkg), version = utils::packageVersion(pkg), detail = detail) else
    cmp_probe_result(tool, detail = paste0("R package ", pkg, " is not installed"), installed = FALSE)
# the wrapper's first line: stop early, with the reason, when the probe says no
cmp_require <- function(name) { p <- ss_cmp_probe(name); if (p$status != "installed") return(ss_status("not_installed", paste0(name, ": ", p$detail))); NULL }

# --- people and variants ------------------------------------------------------------------------------------------------
# cmp_test_idx(ds, args): the variant rows a method tests: null + causal, or args$variants (variant ids or row numbers)
cmp_test_idx <- function(ds, args) {
    v <- args$variants
    if (is.null(v)) return(sort(c(ds$idx$null, ds$idx$causal)))
    idx <- if (is.character(v)) match(unlist(strsplit(v, ",", fixed = TRUE)), ds$variants$variant_id) else as.integer(v)
    if (anyNA(idx) || any(idx < 1 | idx > ds$m)) ss_stop("args$variants names a variant that is not in the dataset")
    sort(unique(idx))
}
# cmp_strata(ds, pooling): list(<stratum> = sample rows). strat: one per ancestry group, in the meta key's order; mega
# and la: everyone as "ALL".
cmp_strata <- function(ds, pooling) {
    if (identical(pooling, "strat")) { s <- lapply(ds$groups, function(g) which(ds$samples$group == g)); names(s) <- ds$groups; s[lengths(s) > 0] }
    else if (pooling %in% c("mega", "la")) list(ALL = seq_len(ds$n))
    else ss_stop("pooling must be strat, mega or la (got '", pooling, "')")
}
# cmp_covars(ds, keep, extra): the covariate matrix of the analysed people, full column rank with the intercept
# (constant and collinear columns dropped, in column order: the earlier column stays; then near-collinear ones until
# every VIF <= vif_max, group dummies first). attr "dropped" names them.
# extra: more columns (n x p, e.g. group indicators of a pooled model).
cmp_covars <- function(ds, keep = seq_len(ds$n), extra = NULL, group_dummies = FALSE, vif_max = 50) {
    X <- ss_covariates(ds)[keep, , drop = FALSE]
    if (group_dummies && length(ds$groups) > 1) {
        g <- ds$samples$group[keep]; lv <- ds$groups[ds$groups %in% g]
        if (length(lv) > 1) { D <- vapply(lv[-1], function(l) as.numeric(g == l), numeric(length(keep))); colnames(D) <- paste0("grp_", make.names(lv[-1])); X <- cbind(X, D) }
    }
    if (!is.null(extra)) X <- cbind(X, extra[keep, , drop = FALSE])
    q <- qr(cbind(1, X), tol = 1e-8)
    ok <- seq_len(ncol(X)) %in% (q$pivot[seq_len(q$rank)] - 1L)
    out <- X[, ok, drop = FALSE]; dropped <- colnames(X)[!ok]
    # Near-collinear columns pass the rank check but not the tools' own checks (plink2 --glm stops when a covariate's
    # variance inflation factor is above 50, its --vif default: seen with K = 5 group dummies next to the ancestry
    # proportions). Columns are dropped one at a time, highest VIF first, a group dummy before any other column,
    # until every VIF is at most vif_max; every comparator gets the same set, and the count is in rule_other.
    repeat {
        if (ncol(out) < 2L) break
        v <- tryCatch(diag(solve(stats::cor(out))), error = function(e) rep(Inf, ncol(out)))
        if (all(is.finite(v) & v <= vif_max)) break
        bad <- which(!is.finite(v) | v > vif_max); g <- bad[startsWith(colnames(out)[bad], "grp_")]
        j <- if (length(g)) g[which.max(v[g])] else bad[which.max(v[bad])]
        dropped <- c(dropped, colnames(out)[j]); out <- out[, -j, drop = FALSE]
    }
    attr(out, "dropped") <- dropped; out
}
# cmp_stratum_check(ph, keep, min_n, min_events): "" when the stratum can be analysed, else the reason
cmp_stratum_check <- function(ph, keep, min_n = 30, min_events = 5) {
    if (length(keep) < min_n) return(sprintf("stratum has %d people, below min_n = %d", length(keep), min_n))
    if (ph$type == "binary") { k <- sum(ph$y[keep] == 1); if (min(k, length(keep) - k) < min_events) return(sprintf("stratum has %d cases / %d controls, below min_events = %d", k, length(keep) - k, min_events)) }
    if (ph$type == "tte" && sum(ph$event[keep] == 1) < min_events) return(sprintf("stratum has %d events, below min_events = %d", sum(ph$event[keep] == 1), min_events))
    if (ph$type == "quantitative" && stats::var(ph$y[keep]) == 0) return("the trait is constant in the stratum")
    ""
}
# cmp_by_stratum(ds, trait, args, one, test): the stratified / pooled driver of every mode-A comparator.
#   one(keep, stratum, ph)  runs the tool on the sample rows `keep` and returns a data.table with variant_id, p and any
#                           of beta se stat df p_base n mac mac_events rule_spa rule_firth rule_refit rule_other test
# A stratum that cannot be analysed (too small, no events) gets ONE '*' row with status not_applicable; a stratum where
# the tool failed gets one '*' row with failed:<why> (pooling = strat only; with one pooled analysis the error goes up
# to the runner). When every stratum ends like that, the whole call is that status.
cmp_by_stratum <- function(ds, trait, args, one, test = "total") {
    ph <- ss_pheno(ds, trait, args$rep)
    strata <- cmp_strata(ds, args$pooling %||% "mega")
    min_n <- cmp_num(args$min_n, 30); min_ev <- cmp_num(args$min_events, 5)
    out <- list(); notes <- character(0)
    for (s in names(strata)) {
        keep <- strata[[s]]
        why <- cmp_stratum_check(ph, keep, min_n, min_ev)
        r <- if (nzchar(why)) ss_status("not_applicable", why) else if (length(strata) == 1L) one(keep, s, ph) else
            tryCatch(one(keep, s, ph), error = function(e) ss_status("failed", conditionMessage(e)))
        if (inherits(r, "ss_status")) { notes <- c(notes, r$status); out[[s]] <- data.table::data.table(stratum = s, variant_id = "*", test = "*", p = NA_real_, status = r$status); next }
        r <- data.table::as.data.table(r)
        if (!nrow(r)) { out[[s]] <- data.table::data.table(stratum = s, variant_id = "*", test = "*", p = NA_real_, status = ss_failed("the tool returned no variant rows")); next }
        if (!"test" %in% names(r)) r[, test := test]
        r[, stratum := s]
        out[[s]] <- r
    }
    res <- data.table::rbindlist(out, fill = TRUE)
    if (all(res$variant_id == "*")) {
        st <- res$status[1]
        return(if (all(res$status == "not_applicable")) ss_status("not_applicable", "no stratum could be analysed") else if (grepl("^failed:", st)) ss_status("failed", sub("^failed:", "", st)) else ss_status(st))
    }
    cmp_finish(res)
}
# cmp_finish(d): tidy a wrapper's rows into what ss_result() would give: p outside (0, 1] or missing -> NA with a status
cmp_finish <- function(d) {
    d <- data.table::as.data.table(d)
    if (!"status" %in% names(d)) d[, status := NA_character_]
    d[!is.na(p) & (p < 0 | p > 1), p := NA_real_]
    d[is.na(status) & is.na(p) & variant_id != "*", status := "failed:no_p"]
    d[is.na(status) & !is.na(p), status := "ok"]
    d[status != "ok", p := NA_real_]
    extra <- setdiff(names(d), SS_METHOD_COLS); if (length(extra)) d[, (extra) := NULL]
    d[]
}
# the effect is reported for ALT (= "A"). A tool that reports it for another allele is turned round here.
cmp_orient <- function(beta, effect_allele, alt = "A", ref = "G") {
    a <- as.character(effect_allele)
    if (!all(a %in% c(alt, ref))) ss_stop("a result row has effect allele '", setdiff(a, c(alt, ref))[1], "', neither ", alt, " (ALT) nor ", ref, " (REF)")
    ifelse(a == alt, beta, -beta)
}
cmp_kv <- function(...) { x <- list(...); x <- x[!vapply(x, function(v) is.null(v) || is.na(v), NA)]; paste0(names(x), "=", gsub("[;=\t ]", "_", vapply(x, function(v) as.character(v)[1], "")), collapse = ";") }

# --- the per-dataset cache ----------------------------------------------------------------------------------------------
# One folder per dataset: args$cache_dir (a folder the chain keeps for the job, shared by its tools and replicates) or,
# without it, a folder under this process's tempdir(). A file set is built under a temporary name and renamed, so two
# tasks that share a cache_dir never read a half-written set.
cmp_cache_dir <- function(ds, args = list()) {
    base <- args$cache_dir %||% file.path(tempdir(), "ss_cmp_cache")
    d <- file.path(base, paste(ds$cell_id, ss_block_tag(ds$block), ds$seed, sep = "_"))
    dir.create(d, recursive = TRUE, showWarnings = FALSE); normalizePath(d)
}
cmp_once <- function(dir, name, build) {
    final <- file.path(dir, name)
    if (file.exists(file.path(final, "_OK"))) return(final)
    tmp <- file.path(dir, sprintf(".%s.tmp%d", name, Sys.getpid())); unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE)
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
    build(tmp)
    writeLines(format(Sys.time(), "%F %T"), file.path(tmp, "_OK"))
    if (!file.rename(tmp, final) && !file.exists(file.path(final, "_OK"))) ss_stop("could not create ", final)
    final
}
cmp_set_idx <- function(ds, set, args = list()) switch(set, test = cmp_test_idx(ds, args), bg = ds$idx$bg, all = seq_len(ds$m), ss_stop("unknown variant set '", set, "'"))
.cmp_set_tag <- function(ds, set, args) if (set == "test" && !is.null(args$variants)) sprintf("test_%d_%.0f", length(cmp_test_idx(ds, args)), sum(as.numeric(cmp_test_idx(ds, args)))) else set
cmp_bim <- function(ds, idx) data.table::data.table(chr = ds$variants$chr[idx], id = ds$variants$variant_id[idx], cm = 0L, pos = ds$variants$pos[idx], a1 = "A", a2 = "G")

# cmp_plink(ds, args, set): prefix of a PLINK 1 fileset (hard calls, everyone) of the variant set: "test" (null +
# causal: what is tested), "bg" (the polygenic-background markers: step 1 / GRM of the tools that fit their own), "all".
# The .bed is written by bin/spagrm.R write_plink_bed() in blocks of variants.
cmp_plink <- function(ds, args = list(), set = "test", block = 512L) {
    dir <- cmp_once(cmp_cache_dir(ds, args), paste0("plink_", .cmp_set_tag(ds, set, args)), function(tmp) {
        idx <- cmp_set_idx(ds, set, args); if (!length(idx)) ss_stop("the dataset has no variant of set '", set, "'")
        pre <- file.path(tmp, "geno"); con <- file(paste0(pre, ".bed"), "wb"); on.exit(close(con), add = TRUE)
        writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)
        part <- file.path(tmp, "part")
        for (lo in seq(1L, length(idx), by = block)) {
            ii <- idx[lo:min(length(idx), lo + block - 1L)]
            G <- t(ss_dose(ss_read_hap(ds, ii)))                                  # variants x samples, ALT counts
            write_plink_bed(G, part, ds$samples$iid, ds$variants$variant_id[ii])
            b <- readBin(paste0(part, ".bed"), "raw", n = file.size(paste0(part, ".bed"))); writeBin(b[-(1:3)], con)
        }
        unlink(paste0(part, c(".bed", ".bim", ".fam")))
        data.table::fwrite(cmp_bim(ds, idx), paste0(pre, ".bim"), sep = "\t", col.names = FALSE)
        data.table::fwrite(data.table::data.table(ds$samples$iid, ds$samples$iid, 0L, 0L, ds$samples$sex, -9L), paste0(pre, ".fam"), sep = "\t", col.names = FALSE)
    })
    file.path(dir, "geno")
}
# cmp_plink_onechr(ds, args, set): the same .bed / .fam (linked) with a .bim that puts every variant on chromosome 1
# at positions 1..m: for a tool that works one chromosome per call and does not use positions (bin/run_spacox.R).
cmp_plink_onechr <- function(ds, args = list(), set = "test") {
    src <- cmp_plink(ds, args, set)
    dir <- cmp_once(cmp_cache_dir(ds, args), paste0("plink1chr_", .cmp_set_tag(ds, set, args)), function(tmp) {
        for (e in c(".bed", ".fam")) if (!file.symlink(paste0(src, e), file.path(tmp, paste0("geno", e)))) file.copy(paste0(src, e), file.path(tmp, paste0("geno", e)))
        b <- data.table::fread(paste0(src, ".bim"), header = FALSE); b[, V1 := 1L]; b[, V4 := seq_len(.N)]
        data.table::fwrite(b, file.path(tmp, "geno.bim"), sep = "\t", col.names = FALSE)
    })
    file.path(dir, "geno")
}
# cmp_pgen_dosage(ds, args, set): prefix of a PLINK 2 fileset with the dosages of hapdose_obs.bin (d1 + d2), made with
# plink2 --import-dosage; NULL when the dataset has no dosage noise (hard calls are then exact) or plink2 is missing.
#   plink2 --import-dosage <file> noheader id-delim? : the PLINK 2 manual, "--import-dosage": "format=1" = one dosage
#   per sample (ALT dosage 0..2 by default, the first allele column = A1); "noheader" with --fam; "skip0/1/2"; "ref-last".
cmp_pgen_dosage <- function(ds, args = list(), set = "test", block = 512L) {
    if (!isTRUE(ds$dosage_noise > 0) || !file.exists(file.path(ds$dir, "hapdose_obs.bin"))) return(NULL)
    plink2 <- ss_find_tool("plink2"); if (is.na(plink2)) return(NULL)
    src <- cmp_plink(ds, args, set)
    dir <- cmp_once(cmp_cache_dir(ds, args), paste0("pgen_", .cmp_set_tag(ds, set, args)), function(tmp) {
        idx <- cmp_set_idx(ds, set, args); f <- file.path(tmp, "dose.txt")
        for (lo in seq(1L, length(idx), by = block)) {
            ii <- idx[lo:min(length(idx), lo + block - 1L)]
            hd <- ss_read_hapdose(ds, ii); D <- t(hd$d1 + hd$d2)
            data.table::fwrite(data.table::data.table(ds$variants$variant_id[ii], "A", "G", round(D, 4)), f, sep = "\t", col.names = FALSE, append = lo > 1L)
        }
        m <- data.table::data.table(ds$variants$chr[idx], ds$variants$variant_id[idx], 0L, ds$variants$pos[idx])
        data.table::fwrite(m, file.path(tmp, "dose.map"), sep = "\t", col.names = FALSE)
        # --import-dosage <file> noheader format=1: columns = variant id, A1, A2, then one A1 dosage (0..2) per sample of
        # --fam; --map gives chromosome and position; ref-last: the second allele column (G) is REF.
        cmp_exec(plink2, c("--import-dosage", f, "noheader", "format=1", "ref-last", "--fam", paste0(src, ".fam"), "--map", file.path(tmp, "dose.map"),
                           "--make-pgen", "--out", file.path(tmp, "geno"), "--threads", "1", "--memory", "2000"), file.path(tmp, "import.log"), "plink2 --import-dosage")
        unlink(f)
    })
    file.path(dir, "geno")
}
# cmp_bgen(ds, args, set): BGEN v1.2 (8 bits, REF first) + .sample of the hard calls, made with plink2 --export
# (PLINK 2 manual, "--export bgen-1.2": 'bits=<n>', 'ref-first'); for tools whose step 2 reads no PLINK file (GATE).
cmp_bgen <- function(ds, args = list(), set = "test") {
    plink2 <- ss_find_tool("plink2"); if (is.na(plink2)) ss_stop("plink2 is needed to write BGEN")
    src <- cmp_plink(ds, args, set)
    dir <- cmp_once(cmp_cache_dir(ds, args), paste0("bgen_", .cmp_set_tag(ds, set, args)), function(tmp)
        cmp_exec(plink2, c("--bfile", src, "--export", "bgen-1.2", "bits=8", "ref-first", "--out", file.path(tmp, "geno"), "--threads", "1", "--memory", "2000"), file.path(tmp, "export.log"), "plink2 --export bgen-1.2"))
    file.path(dir, "geno")
}
# cmp_chrpos(ds, idx, onechr): chromosome and position written for the variants: the dataset's, or (onechr = TRUE)
# everything on "chr1" at 1000, 2000, ...: for a tool that takes one chromosome per call and tests variant by variant
# (the tested variants are unlinked by construction, so nothing is lost).
cmp_chrpos <- function(ds, idx, onechr = FALSE) if (onechr) list(chr = rep("chr1", length(idx)), pos = 1000L * seq_along(idx)) else list(chr = ds$variants$chr[idx], pos = ds$variants$pos[idx])
# cmp_vcf_phased(ds, args, set): phased VCF 4.2 (GT a|b; haplotype 1 | haplotype 2), plain text; bgzipped and tabix-
# indexed when both programs are there ($bgz TRUE). Chromosome names are the dataset's (1..22).
cmp_vcf_phased <- function(ds, args = list(), set = "test", block = 256L, onechr = FALSE) {
    dir <- cmp_once(cmp_cache_dir(ds, args), paste0(if (onechr) "vcf1chr_" else "vcf_", .cmp_set_tag(ds, set, args)), function(tmp) {
        idx <- cmp_set_idx(ds, set, args); f <- file.path(tmp, "geno.vcf"); cp <- cmp_chrpos(ds, idx, onechr)
        writeLines(c("##fileformat=VCFv4.2", paste0("##contig=<ID=", unique(cp$chr), ">"), "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Phased genotype\">",
                     paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", ds$samples$iid), collapse = "\t")), f)
        for (lo in seq(1L, length(idx), by = block)) {
            ii <- idx[lo:min(length(idx), lo + block - 1L)]; h <- ss_read_hap(ds, ii)
            gt <- matrix(paste0(t(h$al1), "|", t(h$al2)), length(ii), ds$n)
            jj <- lo:min(length(idx), lo + block - 1L)
            data.table::fwrite(data.table::data.table(cp$chr[jj], cp$pos[jj], ds$variants$variant_id[ii], "G", "A", ".", "PASS", ".", "GT", gt), f, sep = "\t", col.names = FALSE, append = TRUE)
        }
        bgzip <- ss_find_tool("bgzip"); tabix <- ss_find_tool("tabix")
        if (!is.na(bgzip) && !is.na(tabix)) { cmp_exec(bgzip, c("-f", f), file.path(tmp, "bgzip.log")); cmp_exec(tabix, c("-f", "-p", "vcf", paste0(f, ".gz")), file.path(tmp, "tabix.log")) }
    })
    gz <- file.path(dir, "geno.vcf.gz")
    list(file = if (file.exists(gz)) gz else file.path(dir, "geno.vcf"), bgz = file.exists(gz))
}
# cmp_msp(ds, args, set): the observed local-ancestry calls as an RFMix v2 .msp.tsv: line 1 "#Subpopulation
# order/codes: <label>=0 <label>=1 ...", line 2 "#chm spos epos sgpos egpos n snps <iid>.0 <iid>.1 ...", then one
# window per variant (spos = epos = its position) with the 0-based background of haplotype 1 and 2 of every person.
# (Layout as /FELIX/tutorial/example_inputs/localanc.rfmix.msp.tsv and the RFMix v2 manual.)
cmp_msp <- function(ds, args = list(), set = "test", block = 512L, onechr = FALSE) {
    dir <- cmp_once(cmp_cache_dir(ds, args), paste0(if (onechr) "msp1chr_" else "msp_", .cmp_set_tag(ds, set, args)), function(tmp) {
        idx <- cmp_set_idx(ds, set, args); f <- file.path(tmp, "la.msp.tsv"); cp <- cmp_chrpos(ds, idx, onechr)
        writeLines(c(paste0("#Subpopulation order/codes: ", paste0(ds$anc, "=", seq_len(ds$K) - 1L, collapse = "\t")),
                     paste(c("#chm", "spos", "epos", "sgpos", "egpos", "n snps", as.vector(rbind(paste0(ds$samples$iid, ".0"), paste0(ds$samples$iid, ".1")))), collapse = "\t")), f)
        for (lo in seq(1L, length(idx), by = block)) {
            ii <- idx[lo:min(length(idx), lo + block - 1L)]; h <- ss_read_hap(ds, ii)
            M <- matrix(0L, length(ii), 2L * ds$n); M[, seq(1L, 2L * ds$n, 2L)] <- t(h$an1) - 1L; M[, seq(2L, 2L * ds$n, 2L)] <- t(h$an2) - 1L
            jj <- lo:min(length(idx), lo + block - 1L); p <- cp$pos[jj]
            data.table::fwrite(data.table::data.table(cp$chr[jj], p, p, sprintf("%.6f", p / 1e6), sprintf("%.6f", p / 1e6), 1L, M), f, sep = "\t", col.names = FALSE, append = TRUE)
        }
    })
    file.path(dir, "la.msp.tsv")
}
# cmp_tractor_files(ds, args, set): Tractor's inputs, <prefix>.anc<k>.dosage.txt and <prefix>.anc<k>.hapcount.txt for
# k = 0..K-1 (Tractor README, "Step 2: Running Tractor", --hapdose: "filename.anc0.dosage.txt
# filename.anc0.hapcount.txt ..."): tab-separated, header CHROM POS ID REF ALT <iid>..., one row per variant; dosage =
# ALT copies on background k (0, 1, 2), hapcount = haplotypes on background k. Tractor-Mix reads the dosage files
# (sample ids from column 6 on: TractorMix.score.R).
cmp_tractor_files <- function(ds, args = list(), set = "test", block = 512L) {
    dir <- cmp_once(cmp_cache_dir(ds, args), paste0("tractor_", .cmp_set_tag(ds, set, args)), function(tmp) {
        idx <- cmp_set_idx(ds, set, args)
        for (lo in seq(1L, length(idx), by = block)) {
            ii <- idx[lo:min(length(idx), lo + block - 1L)]; h <- ss_read_hap(ds, ii)
            ad <- ss_anc_dose(h, ds$K); hc <- ss_hapcount(h, ds$K)
            head <- data.table::data.table(CHROM = ds$variants$chr[ii], POS = ds$variants$pos[ii], ID = ds$variants$variant_id[ii], REF = "G", ALT = "A")
            for (k in seq_len(ds$K)) for (w in c("dosage", "hapcount")) {
                M <- t(if (w == "dosage") ad[[k]] else hc[[k]]); storage.mode(M) <- "integer"; colnames(M) <- ds$samples$iid
                data.table::fwrite(cbind(head, M), file.path(tmp, sprintf("la.anc%d.%s.txt", k - 1L, w)), sep = "\t", append = lo > 1L, col.names = lo == 1L)
            }
        }
    })
    file.path(dir, "la")
}
# --- relatedness files --------------------------------------------------------------------------------------------------
# cmp_grm_gcta(ds, args): GCTA sparse GRM <prefix>.grm.sp ("<row> <column> <value>", 0-based, lower triangle with the
# diagonal) + <prefix>.grm.id (FID IID), of the dataset's pedigree GRM (2 x kinship). (GCTA manual, fastGWA,
# "--make-bK-sparse" output / "--grm-sparse" input.)
cmp_grm_gcta <- function(ds, args = list()) {
    dir <- cmp_once(cmp_cache_dir(ds, args), "grm_gcta", function(tmp) {
        k <- ss_fread(file.path(ds$dir, "kinship.tsv"))
        data.table::fwrite(data.table::data.table(k$j - 1L, k$i - 1L, signif(2 * k$kinship, 8)), file.path(tmp, "grm.grm.sp"), sep = "\t", col.names = FALSE)
        data.table::fwrite(data.table::data.table(ds$samples$iid, ds$samples$iid), file.path(tmp, "grm.grm.id"), sep = "\t", col.names = FALSE)
    })
    file.path(dir, "grm")
}
# cmp_grm_saige(ds, args): SAIGE / GATE / FELIX sparse GRM: a MatrixMarket coordinate file (symmetric) + one sample id
# per line (step1_fitNULLGLMM.R --sparseGRMFile / --sparseGRMSampleIDFile: "the sparse GRM file ... in the Matrix
# Market format" as createSparseGRM.R writes it).
cmp_grm_saige <- function(ds, args = list()) {
    dir <- cmp_once(cmp_cache_dir(ds, args), "grm_saige", function(tmp) {
        G <- methods::as(methods::as(ss_read_grm(ds), "generalMatrix"), "TsparseMatrix")
        Matrix::writeMM(G, file.path(tmp, "grm.mtx"))
        writeLines(ds$samples$iid, file.path(tmp, "grm.mtx.sampleIDs.txt"))
    })
    list(mtx = file.path(dir, "grm.mtx"), ids = file.path(dir, "grm.mtx.sampleIDs.txt"))
}
# cmp_has_relatives(ds, keep): is any pair of the analysed people related (an off-diagonal kinship entry)?
cmp_has_relatives <- function(ds, keep = seq_len(ds$n)) { k <- ss_fread(file.path(ds$dir, "kinship.tsv")); any(k$i != k$j & k$i %in% keep & k$j %in% keep) }

# --- phenotype / covariate / sample files (per call: small, they change with the replicate) ---------------------------
# cmp_pheno_table(ds, ph, keep, group_dummies): data.table FID IID, then y (or time, event), then the covariates of
# cmp_covars(); attr "covars" = the covariate names, "dropped" = the ones left out.
cmp_pheno_table <- function(ds, ph, keep, group_dummies = FALSE) {
    X <- cmp_covars(ds, keep, group_dummies = group_dummies)
    d <- data.table::data.table(FID = ds$samples$iid[keep], IID = ds$samples$iid[keep])
    if (ph$type == "tte") { d[, time := ph$time[keep]]; d[, event := ph$event[keep]] } else d[, y := ph$y[keep]]
    d <- cbind(d, data.table::as.data.table(X))
    attr(d, "covars") <- colnames(X); attr(d, "dropped") <- attr(X, "dropped"); d
}
cmp_write_table <- function(d, file, header = TRUE, sep = "\t") { data.table::fwrite(d, file, sep = sep, col.names = header, quote = FALSE, na = "NA"); file }
cmp_keep_file <- function(ds, keep, file) cmp_write_table(data.table::data.table(FID = ds$samples$iid[keep], IID = ds$samples$iid[keep]), file, header = FALSE)
# minor allele count of the ALT dose among the analysed people, and among those with the event / the cases
cmp_mac <- function(ds, idx, keep, ph = NULL) {
    out <- list(mac = numeric(length(idx)), mac_events = rep(NA_real_, length(idx)))
    ev <- if (is.null(ph)) NULL else if (ph$type == "tte") ph$event[keep] == 1 else if (ph$type == "binary") ph$y[keep] == 1 else NULL
    for (lo in seq(1L, length(idx), by = 1024L)) {
        j <- lo:min(length(idx), lo + 1023L); G <- ss_dose(ss_read_hap(ds, idx[j]))[keep, , drop = FALSE]
        ac <- colSums(G); flip <- ac > length(keep)
        out$mac[j] <- ifelse(flip, 2 * length(keep) - ac, ac)
        if (!is.null(ev)) { ace <- colSums(G[ev, , drop = FALSE]); out$mac_events[j] <- ifelse(flip, 2 * sum(ev) - ace, ace) }
    }
    out
}
