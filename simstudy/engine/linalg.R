# simstudy/engine/linalg.R: small linear algebra done for MANY variants at once (no loop over variants)
#   eng_sweep(A, k, d0, tol)   the sweep operator on pivot k of every slice A[v, , ] of a B x p x p array
#   eng_colcumsum(M)           cumulative sums down each column of a matrix
#   eng_components(i, j, n)    connected components (families) of a graph given by its edges
#   eng_blockinv(S, comp)      inverse of a sparse symmetric matrix that is block diagonal over 'comp'
#
# The sweep operator (Goodnight 1979). Sweeping the pivots in a set S of a symmetric matrix [A_SS A_SR; A_RS A_RR] gives
#   [ -A_SS^-1          A_SS^-1 A_SR            ]
#   [ A_RS A_SS^-1      A_RR - A_RS A_SS^-1 A_SR ]
# so with the score vector U appended as one more row and column (corner 0), after sweeping S:
#   the last column holds A_SS^-1 U_S (the estimates), the corner -U_S' A_SS^-1 U_S (minus the chi-square), the diagonal
#   of the S block -diag(A_SS^-1) (minus the variances), and the R block the Schur complement (the conditional information).
# A pivot is swept only where it is usable: finite and above tol x its value before any sweep (d0). 'done' says where.
eng_sweep <- function(A, k, d0 = NULL, tol = 1e-8, do = NULL) {
    p <- dim(A)[2]; d <- A[, k, k]
    ok <- is.finite(d) & d > 0
    if (!is.null(d0)) ok <- ok & d > tol * d0
    if (!is.null(do)) ok <- ok & do
    i <- which(ok)
    if (length(i)) {
        dk <- d[i]
        col <- A[i, , k]; dim(col) <- c(length(i), p)
        sc <- col / dk
        for (b in seq_len(p)) A[i, , b] <- A[i, , b] - col * sc[, b]
        A[i, , k] <- sc; A[i, k, ] <- sc; A[i, k, k] <- -1 / dk
    }
    list(A = A, done = ok, pivot = d)
}
eng_colcumsum <- function(M) {
    n <- nrow(M); if (ncol(M) == 1L) return(matrix(cumsum(M), n, 1L))
    cs <- matrix(cumsum(M), n); off <- c(0, cs[n, -ncol(M)])
    cs - rep(off, each = n)
}
# labels 1..n_comp; people joined by an edge share a label (min-label propagation; families are small, so few passes)
eng_components <- function(i, j, n) {
    lab <- seq_len(n)
    if (!length(i)) return(lab)
    repeat {
        old <- lab; m <- pmin(lab[i], lab[j]); o <- order(m, decreasing = TRUE)
        lab[i[o]] <- m[o]; lab[j[o]] <- m[o]               # duplicates: the last (smallest) assignment wins
        lab <- lab[lab]                                    # pointer jumping
        if (identical(lab, old)) break
    }
    match(lab, unique(lab))
}
# eng_blockinv(S, comp): S sparse symmetric positive definite, zero between different components. Singletons are
# inverted as scalars in one step; each family as one small dense matrix. Value: sparse symmetric (dsCMatrix-like).
eng_blockinv <- function(S, comp) {
    n <- nrow(S); sz <- tabulate(comp); d <- Matrix::diag(S)
    single <- sz[comp] == 1L
    ii <- which(single); jj <- ii; xx <- 1 / d[ii]
    fam <- which(sz > 1L)
    if (length(fam)) {
        mem <- split(which(!single), comp[!single])
        parts <- lapply(mem, function(m) { B <- as.matrix(S[m, m, drop = FALSE]); Bi <- chol2inv(chol((B + t(B)) / 2))
            list(i = rep(m, length(m)), j = rep(m, each = length(m)), x = as.vector(Bi)) })
        ii <- c(ii, unlist(lapply(parts, `[[`, "i"))); jj <- c(jj, unlist(lapply(parts, `[[`, "j"))); xx <- c(xx, unlist(lapply(parts, `[[`, "x")))
    }
    Matrix::sparseMatrix(i = ii, j = jj, x = xx, dims = c(n, n))
}
