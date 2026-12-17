# TEST STUB of simstudy/meta/meta_methods.R (tests/chain only): inverse-variance pooling of the upstream stratum rows.
.stub_fe <- function(up) { up <- up[up$variant_id != "*" & !is.na(up$beta) & !is.na(up$se) & up$se > 0]
    if (!nrow(up)) return(NULL)
    up[, .(beta = sum(beta / se^2) / sum(1 / se^2), se = sqrt(1 / sum(1 / se^2)), k = .N), by = .(variant_id)] }
ss_meta_fe <- function(ds, trait, mode, args) { f <- .stub_fe(args$upstream); if (is.null(f)) return(ss_status("failed", "no usable stratum rows"))
    ss_result(variant_id = f$variant_id, test = "fe", p = 2 * pnorm(-abs(f$beta / f$se)), df = 1, beta = f$beta, se = f$se, stat = f$beta / f$se, rule_other = "stub=1") }
ss_meta_re2 <- function(ds, trait, mode, args) { f <- .stub_fe(args$upstream); if (is.null(f)) return(ss_status("failed", "no usable stratum rows"))
    ss_result(variant_id = f$variant_id, test = "re2", p = 2 * pnorm(-abs(f$beta / f$se)), df = 2, stat = (f$beta / f$se)^2, rule_other = "stub=1") }
ss_meta_mrmega <- function(ds, trait, mode, args) ss_status("not_installed", "stub: MR-MEGA is not run")
ss_meta_megare2 <- function(ds, trait, mode, args) { f <- .stub_fe(args$upstream$strat); m <- args$upstream$mega; m <- m[m$variant_id != "*"]
    if (is.null(f) || !nrow(m)) return(ss_status("failed", "no usable rows")); i <- match(f$variant_id, m$variant_id)
    ss_result(variant_id = f$variant_id, test = "mega_re2", p = pmin(1, 2 * pmin(m$p[i], 2 * pnorm(-abs(f$beta / f$se)))), df = 2, rule_other = "stub=1") }
