.check_smoothing <- function(x) {
  if (!identical(x, "GCV") && !identical(x, "REML_linearized"))
    stop("Use 'GCV' or 'REML_linearized' (one-step approximation).")
  x
}

.working_reml <- function(y, D, penalty, bounds = c(-18, 16)) {
  eig <- eigen(penalty, symmetric = TRUE)
  keep <- eig$values > max(eig$values) * 1e-10
  if (sum(!keep) != 1L || nrow(D) <= 2L)
    stop("Expected a first-difference penalty and residual degrees of freedom.")
  fixed <- cbind(1, D %*% eig$vectors[, !keep, drop = FALSE])
  Z <- D %*% sweep(eig$vectors[, keep, drop = FALSE], 2L, sqrt(eig$values[keep]), "/")
  Q <- qr(fixed)
  if (Q$rank != 2L) stop("Linearized fixed effects are rank deficient.")
  contrasts <- qr.qty(Q, cbind(y, Z))[-(1:2), , drop = FALSE]
  r <- contrasts[, 1L]
  U <- svd(contrasts[, -1L, drop = FALSE], nv = 0L)
  a <- drop(crossprod(U$u, r))
  rest <- sum((r - U$u %*% a)^2)

  criterion <- function(log_sp) {
    rel <- U$d^2 * exp(-log_sp)
    rss <- rest + sum(a^2 / (1 + rel))
    sum(log1p(rel)) + length(r) * log(max(rss, .Machine$double.xmin) / length(r))
  }

  grid <- seq(bounds[1L], bounds[2L], length.out = 35L)
  scores <- vapply(grid, criterion, numeric(1L))
  interior <- 2:(length(grid)-1L)
  local <- interior[scores[interior] <= scores[interior-1L] &
                    scores[interior] < scores[interior+1L]]
  candidates <- c(bounds, vapply(local, function(i)
    stats::optimize(criterion, grid[c(i-1L,i+1L)], tol=1e-7)$minimum, numeric(1)))
  candidates[which.min(vapply(candidates, criterion, numeric(1)))]
}

.mpi_reml <- function(dat, J, pilot) {
  if (!isTRUE(pilot$conv)) stop("Initial monotone SCAM did not converge.")
  X <- stats::predict(pilot, newdata=dat, type="lpmatrix")[, -1L, drop=FALSE]
  P <- pilot$smooth[[1L]]$S[[1L]]
  b <- pilot$beta[-1L]
  if (!identical(as.logical(pilot$p.ident), c(FALSE,rep(TRUE,ncol(X)))) ||
      !isTRUE(all.equal(as.numeric(X %*% exp(b) + pilot$beta[1L]),
                        as.numeric(pilot$linear.predictors), tolerance=1e-7)))
    stop("Incompatible SCAM basis or coefficient transformation.")

  if (all(crossprod(X,dat$z-mean(dat$z)) <= 0)) {
    attr(pilot,"smoothing_selection") <- "Constant boundary"
    return(pilot)
  }
  D <- sweep(X,2L,exp(b),"*")
  y <- dat$z - pilot$linear.predictors + drop(D %*% b)
  rho <- .working_reml(y,D,P)
  lambda <- exp(rho)
  obj <- scam::scam(z ~ s(t, k = J, bs = "mpi"), data = dat,
                    family = stats::gaussian(), sp = lambda)
  if (!isTRUE(obj$conv) || !isTRUE(all.equal(as.numeric(obj$sp), lambda)))
    stop("Fixed-penalty SCAM fit failed in linearized REML.")
  obj$call$sp <- lambda

  attr(obj,"smoothing_selection") <- "One-step linearized REML"
  obj
}
