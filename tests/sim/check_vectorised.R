#!/usr/bin/env Rscript
# check_vectorised.R: the simulations' vectorised Cox score / information (sim_common.R) equal the
# pipeline's per-variant cox_ops() (bin/tractor_model.R), with covariates. Prints "vectorised == cox_ops".
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "sim_common.R"))
set.seed(11); n <- 300
X <- cbind(x1 = rbinom(n, 1, 0.5), x2 = rnorm(n)); t_ev <- rexp(n, exp(0.5 * X[, 1])); u <- runif(n)
cmax <- censor_for_rate(t_ev, 0.3, u); time <- round(pmin(t_ev, cmax * u), 3); event <- as.integer(t_ev <= cmax * u)
cn <- cox_null(time, event, X); G <- matrix(rbinom(n * 5, 2, 0.1), n, 5)
uv <- cox_UV(cn, G)
ops <- cox_ops(time, event, as.numeric(cn$fit$linear.predictors), X)
V1 <- sapply(1:5, function(j) as.numeric(ops$proj_crossprod(G[, j, drop = FALSE])))
U1 <- as.numeric(crossprod(G, ops$PY))
# the 3-column block (as the local-ancestry simulation: LA and dose columns) against proj_crossprod of the same design
D3 <- list(rbinom(n, 2, 0.5) + 0 * G[, 1:2], G[, 1:2], G[, 3:4]); D3 <- lapply(D3, function(m) matrix(m, n, 2))
bm <- block_MU_cox(cn, D3); M1 <- ops$proj_crossprod(cbind(D3[[1]][, 1], D3[[2]][, 1], D3[[3]][, 1]))
ok <- max(abs(uv$V - V1)) < 1e-8 && max(abs(uv$U - U1)) < 1e-8 && max(abs(bm$M[1, , ] - M1)) < 1e-8 &&
      max(abs(bm$U[1, ] - as.numeric(crossprod(cbind(D3[[1]][, 1], D3[[2]][, 1], D3[[3]][, 1]), ops$PY)))) < 1e-8
cat(if (ok) "vectorised == cox_ops" else sprintf("MISMATCH: V %.3g U %.3g", max(abs(uv$V - V1)), max(abs(uv$U - U1))), "\n")
quit(status = !ok)
