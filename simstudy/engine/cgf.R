# simstudy/engine/cgf.R: component (c), the genotype null distribution, and THE saddlepoint routine
# ---------------------------------------------------------------------------------------------------------------------
# One cumulant generating function (CGF), built haplotype by haplotype, the genotype random and the residuals fixed
# (design note "One saddlepoint correction", 16 Dec 2026, section 3). A score is S = sum over haplotypes u of w_u X_u,
# X_u = the allele on haplotype u (0 / 1), w_u = (residual of the person) x (the test's weight of the haplotype's
# local-ancestry background). Its ingredients are OPTIONS of this one builder, never separate corrections:
#   allele-frequency model  q_u = P(X_u = 1)                                       eng_af()
#       "pooled"      one frequency per variant                                     (the plain retrospective form)
#       "individual"  by the person's global ancestry                               (SPAmix-type)
#       "local"       by the haplotype's local-ancestry background                  (SPAmix-local-type)
#       "both"        by background, and by global ancestry inside a background     (the melded form)
#       "stacked"     the individual and the local factor MULTIPLIED                (negative control: frequency twice)
#   dependence
#       independent   every haplotype its own Bernoulli
#       pairs         two relatives' haplotypes are one inherited copy with a probability that comes from the pair's
#                     IBD probabilities and, in mode B, from both people's local ancestry at the variant (SPAGRM-type,
#                     extended to haplotype-specific frequencies). A pair of relatives is exact; a family of three or
#                     more is the sum of its pairwise terms (variance exact, higher cumulants pairwise: OURS, untested
#                     beyond pairs).
#   estimated frequencies   the distribution is taken GIVEN the allele count of each frequency group (the variant, or
#                     each background): a double saddlepoint, as bin/tractor_model.R cgf_binom_cond, here with pairs.
# K(z, tau) = sum_u [log(1 + exp(lq_u + tau_g(u) + z w_u)) - log(1 + exp(lq_u))]  + sum over related pairs of
#             log sum_states pi_s exp(lambda_s)       (lambda_s = the state's log MGF minus the independent one)
# and each ingredient drops out by itself: no related pair -> no pair term; one background -> one group; no frequency
# gradient -> q_u = the group's frequency; no skew -> the saddlepoint p equals the normal p of the same variance.
# The saddlepoint (eng_spa_tail) is ONE routine: Newton on (z, tau) for all tests at once, then Barndorff-Nielsen's
# formula with Skovgaard's conditional (double-saddlepoint) factor.
# ---------------------------------------------------------------------------------------------------------------------
.l1p <- function(e) pmax(e, 0) + log1p(exp(-abs(e)))

# eng_af_fit(Dk, Hk, Xa, ...): q of every person for one frequency group, n x B. Linear regression of the alleles on
# the global-ancestry design Xa (n x p, intercept first), haplotypes as observations (weights Hk): a person's expected
# frequency is linear in the global ancestry proportions. The gradient is kept only when the group has more than
# min_mac minor allele copies and its F test is below slope_p (SPAmix keeps only significant PCs and falls back to the
# pooled frequency at 20 copies or fewer); else the pooled frequency. Value: list(q, used (B logical), q0).
eng_af_fit <- function(Dk, Hk, Xa, min_mac = 20, slope_p = 0.05) {
    n <- nrow(Dk); B <- ncol(Dk); p <- ncol(Xa)
    Tk <- colSums(Dk); Hs <- colSums(Hk); q0 <- ifelse(Hs > 0, Tk / Hs, 0)
    Q <- matrix(q0, n, B, byrow = TRUE); used <- rep(FALSE, B)
    if (p < 2L) return(list(q = Q, used = used, q0 = q0))
    A <- array(0, c(B, p + 1L, p + 1L))
    for (a in seq_len(p)) { for (b in a:p) { v <- as.numeric(crossprod(Xa[, a] * Xa[, b], Hk)); A[, a, b] <- v; A[, b, a] <- v }
        v <- as.numeric(crossprod(Xa[, a], Dk)); A[, a, p + 1L] <- v; A[, p + 1L, a] <- v }
    d0 <- vapply(seq_len(p), function(a) A[, a, a], numeric(B)); dim(d0) <- c(B, p)
    for (a in seq_len(p)) A <- eng_sweep(A, a, d0[, a], tol = 1e-8)$A
    coef <- A[, seq_len(p), p + 1L]; dim(coef) <- c(B, p)
    F <- Xa %*% t(coef)                                                       # n x B fitted frequency
    rss1 <- colSums(Dk * (1 - F)^2 + (Hk - Dk) * F^2); rss0 <- Hs * q0 * (1 - q0)
    df2 <- pmax(Hs - p, 1)
    pv <- stats::pf(pmax(rss0 - rss1, 0) / (p - 1) / (rss1 / df2), p - 1, df2, lower.tail = FALSE)
    used <- pmin(Tk, Hs - Tk) > min_mac & is.finite(pv) & pv < slope_p
    if (any(used)) {
        lo <- q0[used] / 20; hi <- 1 - (1 - q0[used]) / 20
        Fu <- F[, used, drop = FALSE]
        Q[, used] <- pmin(pmax(Fu, rep(lo, each = n)), rep(hi, each = n))
    }
    list(q = Q, used = used, q0 = q0)
}
# eng_af(model, D, H, Xa): the frequency of every (person, background) of a block.
#   D, H: lists over the K backgrounds of n x B matrices (ALT dose and haplotype count); mode A passes one "background".
# Value: list(model, groups = "all" | "bg", K, base (B x K: q without a gradient), arr (NULL, or list over K of n x B),
#             n_grad (B: how many frequency groups kept a gradient))
eng_af <- function(model = c("pooled", "individual", "local", "both", "stacked"), D, H, Xa = NULL, min_mac = 20, slope_p = 0.05) {
    model <- match.arg(model); K <- length(D); B <- ncol(D[[1]]); n <- nrow(D[[1]])
    Dt <- Reduce(`+`, D); Ht <- Reduce(`+`, H); qp <- colSums(Dt) / pmax(colSums(Ht), 1)
    ql <- vapply(seq_len(K), function(k) { hs <- colSums(H[[k]]); ifelse(hs > 0, colSums(D[[k]]) / pmax(hs, 1), 0) }, numeric(B)); dim(ql) <- c(B, K)
    out <- list(model = model, K = K, groups = if (model %in% c("pooled", "individual")) "all" else "bg",
                base = if (model %in% c("pooled", "individual")) matrix(qp, B, K) else ql, arr = NULL, n_grad = integer(B))
    if (model == "pooled" || model == "local") return(out)
    if (is.null(Xa) || ncol(Xa) < 2L) return(out)                              # no global-ancestry variation: the gradient drops out
    if (model == "individual") {
        f <- eng_af_fit(Dt, Ht, Xa, min_mac, slope_p)
        if (any(f$used)) { out$arr <- rep(list(f$q), K); out$n_grad <- as.integer(f$used) }
    } else if (model == "both") {
        fits <- lapply(seq_len(K), function(k) eng_af_fit(D[[k]], H[[k]], Xa, min_mac, slope_p))
        ng <- Reduce(`+`, lapply(fits, function(f) as.integer(f$used)))
        if (any(ng > 0L)) { out$arr <- lapply(fits, `[[`, "q"); out$n_grad <- ng }
    } else {                                                                   # stacked: q_i(global) x q_k(local) / q(pooled)
        f <- eng_af_fit(Dt, Ht, Xa, min_mac, slope_p)
        out$arr <- lapply(seq_len(K), function(k) { r <- ifelse(qp > 0, ql[, k] / qp, 1); q <- f$q * rep(r, each = n)
            pmin(pmax(q, rep(ql[, k] / 20, each = n)), 1 - 1e-6) })
        out$n_grad <- as.integer(f$used)
    }
    out
}
# q of the people (rows) at variants vcols on the background of matrix bg (n x T, values 1..K)
eng_af_get <- function(af, vcols, bg) {
    n <- nrow(bg); T <- ncol(bg)
    if (is.null(af$arr)) return(matrix(af$base[cbind(rep(vcols, each = n), as.vector(bg))], n, T))
    out <- matrix(0, n, T)
    for (k in seq_len(af$K)) { m <- bg == k; if (any(m)) out[m] <- af$arr[[k]][, vcols, drop = FALSE][m] }
    out
}

# eng_pairs(ibd, keep, samples): the related pairs among the analysed people (rows 'keep' of the dataset).
#   ibd: data.table(i, j, ibd1, ibd2) (dataset row numbers). pm: P x 4 prior of WHICH haplotypes are the shared copy when
#   one is shared, matchings in the order (i1,j1) (i1,j2) (i2,j1) (i2,j2): 1/4 each, except parent and child when the
#   parent is in the dataset (the dataset's haplotype 1 is paternal, 2 maternal): the child's haplotype from that parent,
#   either of the parent's.
eng_pairs <- function(ibd, keep, samples) {
    if (is.null(ibd) || !nrow(ibd)) return(NULL)
    pos <- match(seq_len(nrow(samples)), keep)
    pi_ <- pos[ibd$i]; pj <- pos[ibd$j]; ok <- !is.na(pi_) & !is.na(pj) & (ibd$ibd1 > 0 | ibd$ibd2 > 0)
    if (!any(ok)) return(NULL)
    ib <- ibd[ok]; pi_ <- pi_[ok]; pj <- pj[ok]; P <- length(pi_)
    pm <- matrix(0.25, P, 4)
    id <- samples$iid; pid <- samples$pid; mid <- samples$mid
    jf <- pid[ib$i] == id[ib$j]; jm <- mid[ib$i] == id[ib$j]                   # j is i's father / mother: i's haplotype 1 / 2
    if_ <- pid[ib$j] == id[ib$i]; im <- mid[ib$j] == id[ib$i]                  # i is j's father / mother: j's haplotype 1 / 2
    pm[jf, ] <- rep(c(0.5, 0.5, 0, 0), each = sum(jf)); pm[jm, ] <- rep(c(0, 0, 0.5, 0.5), each = sum(jm))
    pm[if_, ] <- rep(c(0.5, 0, 0.5, 0), each = sum(if_)); pm[im, ] <- rep(c(0, 0.5, 0, 0.5), each = sum(im))
    list(i = pi_, j = pj, ibd1 = ib$ibd1, ibd2 = ib$ibd2, pm = pm, P = P)
}
# the state priors of every pair at the chunk's columns, given local ancestry (bgU: 2n x T, or NULL in mode A; share:
# n x K background shares of each person, the chance that a haplotype NOT shared with the relative sits on a background)
.eng_pair_priors <- function(pr, n, T, bgU, share) {
    P <- pr$P; a <- list(pr$i, pr$i + n); b <- list(pr$j, pr$j + n)
    mm <- list(c(1, 1), c(1, 2), c(2, 1), c(2, 2)); lik <- vector("list", 4)
    for (m in 1:4) {
        if (is.null(bgU)) lik[[m]] <- matrix(1, P, T)
        else { ba <- bgU[a[[mm[[m]][1]]], , drop = FALSE]; bb <- bgU[b[[mm[[m]][2]]], , drop = FALSE]
            sh <- matrix(pmax(share[cbind(rep(pr$j, T), as.vector(bb))], 0.02), P, T)
            lik[[m]] <- (ba == bb) / sh }
    }
    w <- c(list(matrix(1 - pr$ibd1 - pr$ibd2, P, T)), lapply(1:4, function(m) pr$ibd1 * pr$pm[, m] * lik[[m]]),
           list(pr$ibd2 / 2 * lik[[1]] * lik[[4]], pr$ibd2 / 2 * lik[[2]] * lik[[3]]))
    tot <- Reduce(`+`, w); none <- !(tot > 0)
    w <- lapply(w, function(x) { x <- x / tot; x[none] <- 0; x }); w[[1]][none] <- 1   # no state fits the calls: unshared here
    list(w = w, a = a, b = b, mm = mm)
}

# eng_cgf_chunk(...): what the evaluator needs for T tests (columns).
#   W, Q    2n x T weights and frequencies of the haplotype units (rows 1..n haplotype 1, n+1..2n haplotype 2)
#   GR      2n x T frequency group of each unit (1..G), or NULL for one group
#   BG      2n x T background (mode B: for the pairs' matching), or NULL
#   Tg      T x G observed allele count of each group; s the observed score
eng_cgf_chunk <- function(W, Q, GR, G, Tg, BG = NULL, pairs = NULL, share = NULL, calibrate = FALSE) {
    U <- nrow(W); T <- ncol(W); n <- U / 2L
    Q <- pmin(pmax(Q, 1e-12), 1 - 1e-12)
    # a group with no ALT copy, or no REF copy, has nothing random: its units leave (weight 0, no group)
    if (is.null(GR)) { GRx <- NULL; Hg <- matrix(U, T, 1) }
    else { Hg <- vapply(seq_len(G), function(g) colSums(GR == g), numeric(T)); dim(Hg) <- c(T, G)
        dead <- Tg <= 1e-9 | Tg >= Hg - 1e-9
        GRx <- GR
        if (any(dead)) { dd <- matrix(dead[cbind(rep(seq_len(T), each = U), as.vector(GR))], U, T); GRx[dd] <- 0L; W[dd] <- 0; Q[dd] <- 1e-12 } }
    LQ <- stats::qlogis(Q)
    ch <- list(W = W, LQ = LQ, GR = GRx, G = G, U = U, T = T, n = n, Tg = Tg, pairs = NULL)
    if (calibrate) {                                                           # shift each group's logit so that sum q = the count
        tau <- matrix(0, T, G)
        for (it in 1:8) {
            E <- LQ + .eng_tau_mat(ch, cbind(0, tau)); P <- stats::plogis(E); V <- P * (1 - P)
            gs <- .eng_gsum(ch, P); gv <- .eng_gsum(ch, V); st <- ifelse(gv > 1e-10, (Tg - gs) / gv, 0)
            tau <- tau + pmax(pmin(st, 3), -3); if (max(abs(st)) < 1e-10) break
        }
        ch$LQ <- LQ <- LQ + .eng_tau_mat(ch, cbind(0, tau))
    }
    ch$L0 <- .l1p(LQ)
    if (!is.null(pairs) && pairs$P > 0) {
        pp <- .eng_pair_priors(pairs, n, T, BG, share)
        qs <- lapply(pp$mm, function(m) { qa <- stats::plogis(LQ[pp$a[[m[1]]], , drop = FALSE]); qb <- stats::plogis(LQ[pp$b[[m[2]]], , drop = FALSE]); stats::qlogis((qa + qb) / 2) })
        ch$pairs <- c(pp, list(P = pairs$P, lqs = qs, l0s = lapply(qs, .l1p)))
    }
    ch
}
.eng_tau_mat <- function(ch, theta) {                                           # tau of each unit's group, U x T
    if (is.null(ch$GR)) return(matrix(rep(theta[, 2L], each = ch$U), ch$U, ch$T))
    tm <- cbind(0, theta[, -1L, drop = FALSE])
    matrix(tm[cbind(rep(seq_len(ch$T), each = ch$U), as.vector(ch$GR) + 1L)], ch$U, ch$T)
}
.eng_gsum <- function(ch, M) {                                                  # T x G sums by group
    if (is.null(ch$GR)) return(matrix(colSums(M), ch$T, 1L))
    out <- vapply(seq_len(ch$G), function(g) colSums(M * (ch$GR == g)), numeric(ch$T)); dim(out) <- c(ch$T, ch$G); out
}

# eng_cgf_eval(ch, theta): K, its gradient (T x (G+1): z first) and Hessian (T x (G+1) x (G+1)) at theta (T x (G+1))
eng_cgf_eval <- function(ch, theta) {
    U <- ch$U; T <- ch$T; G <- ch$G; p <- G + 1L; W <- ch$W
    TAU <- .eng_tau_mat(ch, theta)
    E <- ch$LQ + TAU + W * rep(theta[, 1L], each = U)
    L <- .l1p(E) - ch$L0; P <- stats::plogis(E); V <- P * (1 - P)
    K <- colSums(L)
    grad <- cbind(colSums(W * P), .eng_gsum(ch, P))
    H <- array(0, c(T, p, p)); WV <- W * V
    H[, 1L, 1L] <- colSums(W * WV)
    hzg <- .eng_gsum(ch, WV); hgg <- .eng_gsum(ch, V)
    for (g in seq_len(G)) { H[, 1L, g + 1L] <- hzg[, g]; H[, g + 1L, 1L] <- hzg[, g]; H[, g + 1L, g + 1L] <- hgg[, g] }
    pr <- ch$pairs
    if (!is.null(pr)) {
        Pn <- pr$P; z <- rep(theta[, 1L], each = Pn)
        rows <- list(a1 = pr$a[[1]], a2 = pr$a[[2]], b1 = pr$b[[1]], b2 = pr$b[[2]])
        sub <- function(M, r) M[r, , drop = FALSE]
        hp <- lapply(rows, function(r) list(L = sub(L, r), P = sub(P, r), V = sub(V, r), W = sub(W, r), tau = sub(TAU, r),
                                             g = if (is.null(ch$GR)) NULL else sub(ch$GR, r)))
        ia <- c("a1", "a2"); ib <- c("b1", "b2")
        st <- vector("list", 4)                                                # the four one-copy matchings
        for (m in 1:4) {
            A <- hp[[ia[pr$mm[[m]][1]]]]; Bh <- hp[[ib[pr$mm[[m]][2]]]]
            ws <- A$W + Bh$W; Es <- pr$lqs[[m]] + 2 * A$tau + z * ws
            Ls <- .l1p(Es) - pr$l0s[[m]]; Ps <- stats::plogis(Es); Vs <- Ps * (1 - Ps)
            st[[m]] <- list(lam = Ls - A$L - Bh$L, dz = Ps * ws - A$P * A$W - Bh$P * Bh$W, dt = 2 * Ps - A$P - Bh$P, g = A$g,
                            hzz = Vs * ws^2 - A$V * A$W^2 - Bh$V * Bh$W^2, hzg = 2 * Vs * ws - A$V * A$W - Bh$V * Bh$W, hgg = 4 * Vs - A$V - Bh$V)
        }
        lam <- list(st[[1]]$lam, st[[2]]$lam, st[[3]]$lam, st[[4]]$lam, st[[1]]$lam + st[[4]]$lam, st[[2]]$lam + st[[3]]$lam)
        mx <- pmax(0, do.call(pmax, lam))
        om <- c(list(pr$w[[1]] * exp(-mx)), lapply(1:6, function(s) pr$w[[s + 1L]] * exp(lam[[s]] - mx)))
        tot <- Reduce(`+`, om); K <- K + colSums(log(tot) + mx)
        om <- lapply(om, function(x) x / tot)
        Om <- list(om[[2]] + om[[6]], om[[3]] + om[[7]], om[[4]] + om[[7]], om[[5]] + om[[6]])   # weight of each shared copy
        # each state's difference from "nothing shared", as a (P x T) x p array
        Dm <- lapply(1:4, function(m) { d <- array(0, c(Pn, T, p)); d[, , 1L] <- st[[m]]$dz
            if (is.null(st[[m]]$g)) d[, , 2L] <- st[[m]]$dt else for (g in seq_len(G)) d[, , g + 1L] <- st[[m]]$dt * (st[[m]]$g == g)
            d })
        Ds <- c(Dm, list(Dm[[1]] + Dm[[4]], Dm[[2]] + Dm[[3]]))
        mean_d <- array(0, c(Pn, T, p)); for (s in 1:6) mean_d <- mean_d + as.vector(om[[s + 1L]]) * Ds[[s]]
        csum <- function(M) colSums(matrix(M, Pn, T))
        for (a in seq_len(p)) {
            grad[, a] <- grad[, a] + csum(mean_d[, , a])
            for (b in a:p) {
                cv <- -mean_d[, , a] * mean_d[, , b]
                for (s in 1:6) cv <- cv + om[[s + 1L]] * Ds[[s]][, , a] * Ds[[s]][, , b]
                v <- csum(cv); H[, a, b] <- H[, a, b] + v; if (b != a) H[, b, a] <- H[, b, a] + v
            }
        }
        for (m in 1:4) {
            H[, 1L, 1L] <- H[, 1L, 1L] + colSums(Om[[m]] * st[[m]]$hzz)
            for (g in seq_len(G)) {
                mk <- if (is.null(st[[m]]$g)) 1 else (st[[m]]$g == g)
                v <- colSums(Om[[m]] * st[[m]]$hzg * mk); H[, 1L, g + 1L] <- H[, 1L, g + 1L] + v; H[, g + 1L, 1L] <- H[, g + 1L, 1L] + v
                H[, g + 1L, g + 1L] <- H[, g + 1L, g + 1L] + colSums(Om[[m]] * st[[m]]$hgg * mk)
            }
        }
    }
    list(K = K, grad = grad, H = H)
}
# the profile pieces of a Hessian: det of the tau block (over the groups that exist) and K_zz given the counts
.eng_profile <- function(H, G) {
    A <- H; ld <- numeric(dim(H)[1]); bad <- rep(FALSE, dim(H)[1])
    for (g in seq_len(G)) { d <- A[, g + 1L, g + 1L]; sw <- eng_sweep(A, g + 1L, do = d > 1e-8); A <- sw$A
        ld <- ld + ifelse(sw$done, log(pmax(d, 1e-300)), 0); bad <- bad | (!is.finite(d)) | (d < -1e-8) }
    list(kzz = A[, 1L, 1L], logdet = ld, bad = bad, A = A)
}

# eng_spa_tail(ch, s, upper): P(S >= s | the allele counts) (upper) or P(S <= s | ...), for the T tests of a chunk.
# Value: list(p, z (the saddlepoint), converged). p is NA where no saddlepoint was found.
eng_spa_tail <- function(ch, s, maxit = 80L, tol = 1e-9) {
    T <- ch$T; G <- ch$G; p <- G + 1L
    theta <- matrix(0, T, p); target <- cbind(s, ch$Tg)
    e0 <- eng_cgf_eval(ch, theta); pf0 <- .eng_profile(e0$H, G)
    sc <- matrix(1, T, p); sc[, 1L] <- sqrt(pmax(pf0$kzz, 1e-300)); for (g in seq_len(G)) sc[, g + 1L] <- sqrt(pmax(e0$H[, g + 1L, g + 1L], 1))
    wmax <- pmax(apply(abs(ch$W), 2, max), 1e-300)
    live <- rep(TRUE, T); conv <- rep(FALSE, T); ev <- e0
    for (it in seq_len(maxit)) {
        g <- ev$grad - target; g[, -1L][abs(ev$H[cbind(rep(seq_len(T), G), rep(seq_len(G) + 1L, each = T), rep(seq_len(G) + 1L, each = T))]) <= 1e-8] <- 0
        err <- apply(abs(g) / sc, 1, max)
        conv <- conv | (live & is.finite(err) & err < tol); live <- live & !conv & is.finite(err)
        if (!any(live)) break
        A <- array(0, c(T, p + 1L, p + 1L)); A[, seq_len(p), seq_len(p)] <- ev$H; A[, seq_len(p), p + 1L] <- g; A[, p + 1L, seq_len(p)] <- g
        okp <- rep(TRUE, T)
        for (a in c(seq_len(G) + 1L, 1L)) { sw <- eng_sweep(A, a, do = A[, a, a] > 1e-8); A <- sw$A; if (a == 1L) okp <- okp & sw$done }
        step <- -A[, seq_len(p), p + 1L]; dim(step) <- c(T, p)
        for (g2 in seq_len(G)) step[abs(ev$H[, g2 + 1L, g2 + 1L]) <= 1e-8, g2 + 1L] <- 0
        live <- live & okp & is.finite(rowSums(step))
        f <- pmin(1, 3 / pmax(abs(step[, 1L]) * wmax, apply(abs(step[, -1L, drop = FALSE]), 1, max), 1e-300))
        step <- step * f; step[!live, ] <- 0
        theta <- theta + step
        ev <- eng_cgf_eval(ch, theta)
        live <- live & is.finite(ev$K)
        if (!any(live)) break
    }
    pf <- .eng_profile(ev$H, G)
    zh <- theta[, 1L]
    l <- rowSums(theta * target) - ev$K                                        # theta'x - K at the saddlepoint (0 at theta = 0)
    w <- sign(zh) * sqrt(pmax(2 * l, 0))
    u <- zh * sqrt(pmax(pf$kzz, 0) * exp(pf$logdet - pf0$logdet))
    ws <- w + log(u / w) / w
    pt <- stats::pnorm(-abs(ws))
    small <- abs(w) < 1e-7; pt[small & conv] <- 0.5
    bad <- !conv | pf$bad | !is.finite(pt) | !(u / w > 0)
    bad[small & conv] <- FALSE
    pt[bad] <- NA_real_
    list(p = pt, z = zh, converged = conv, beyond = !conv & abs(zh) * wmax > 15, kzz0 = pf0$kzz, mean = e0$grad[, 1L])
}
# two-sided p of the observed scores s: P(S >= m + |d|) + P(S <= m - |d|), d = s - mean. scale: divide the deviation by it
# first (1 = the correction as designed; the double-correction control passes sqrt(variance ratio)).
eng_spa_two_sided <- function(ch, s, scale = 1) {
    e0 <- eng_cgf_eval(ch, matrix(0, ch$T, ch$G + 1L)); v0 <- .eng_profile(e0$H, ch$G)$kzz
    okv <- is.finite(v0) & v0 > 0; sdv <- ifelse(okv, sqrt(v0), 1)
    ch$W <- ch$W / rep(sdv, each = ch$U)                                       # unit variance: the tolerances are then scale-free
    m <- e0$grad[, 1L] / sdv; d <- abs(s / sdv - m) / scale
    sgn <- sign(s / sdv - m); sgn[sgn == 0] <- 1
    obs <- eng_spa_tail(ch, m + sgn * d); ref <- eng_spa_tail(ch, m - sgn * d)
    pr <- ref$p; pr[is.na(pr) & ref$beyond] <- 0                               # the mirror value is beyond what S can reach
    p <- pmin(obs$p + pr, 1); p[!okv] <- NA_real_
    list(p = p, failed = is.na(p), mean = m * sdv, var = v0)
}
