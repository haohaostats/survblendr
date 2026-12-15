.cutoff_weight <- function(times, S_obs, S_ext, t_obs, ...,
                           fit = weight_fit_scam_tau(times, S_obs, S_ext, ...)) {
  stopifnot(length(t_obs) == 1L, t_obs %in% times, t_obs < max(times),
            all(diff(S_obs) <= 0), all(diff(S_ext) <= 0))
  span <- max(times) - t_obs
  u <- pmax(0, (times - t_obs) / span)
  g <- u^2 * (3 - 2 * u)
  q <- g * fit$pi
  dq <- g * fit$dpi + 6 * u * (1 - u) * fit$pi / span

  eps <- .Machine$double.xmin
  A <- -log(pmax(S_obs, eps))
  B <- -log(pmax(S_ext, eps))
  ha <- num_deriv(times, A)
  hb <- num_deriv(times, B)
  slope <- q * (hb - ha) + dq * (B - A)
  intercept <- c(ha, diff(A))
  change <- c(slope, diff(q * (B - A)))
  neg <- change < 0
  scale <- min(1, intercept[neg] / -change[neg])

  fit$pi <- scale * q
  fit$dpi <- scale * dq
  fit$scale <- scale
  fit$hmin <- min(ha + scale * slope)
  S <- blend_curves(S_obs, S_ext, fit$pi)
  fit$ok <- is.finite(fit$hmin) && fit$hmin >= -1e-10 &&
    all(diff(fit$pi) >= -1e-12) && all(diff(S) <= 1e-12)
  if (!fit$ok) stop("Invalid blended curve on the prediction grid.")
  fit
}
