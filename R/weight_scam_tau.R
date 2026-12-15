weight_fit_scam_tau <- function(times, S_obs, S_ext, J = 10, tau_step = 1.5, tau_max = 1e6,
                                smoothing = "REML_linearized") {
  smoothing <- .check_smoothing(smoothing)
  if (!requireNamespace("scam", quietly = TRUE))
    stop("Package 'scam' is required. Please install.packages('scam').")

  stopifnot(length(times) >= 2L, all(is.finite(times)), all(times >= 0),
            all(diff(times) > 0), length(times) == length(S_obs),
            length(times) == length(S_ext), all(S_obs >= 0 & S_obs <= 1),
            all(S_ext >= 0 & S_ext <= 1),
            length(tau_step) == 1L, is.finite(tau_step), tau_step > 1,
            length(tau_max) == 1L, is.finite(tau_max), tau_max >= 1)
  eps <- .Machine$double.eps
  H_obs <- -log(pmax(S_obs, eps))
  H_ext <- -log(pmax(S_ext, eps))
  z <- log(pmax(H_obs, eps)) - log(pmax(H_ext, eps))
  if (times[1L] == 0 && H_obs[1L] == 0 && H_ext[1L] == 0) {
    valid <- which(times > 0 & H_obs > eps & H_ext > eps)
    if (!length(valid)) stop("No valid positive-time cumulative hazard contrast.")
    z[1L] <- z[valid[1L]]
  }
  dat <- data.frame(t = times, z = z)
  fit <- scam::scam(z ~ s(t, k = J, bs = "mpi"), data = dat, family = stats::gaussian())

  if (smoothing == "REML_linearized") {
    fit <- .mpi_reml(dat, J, fit)
  } else {
    attr(fit, "smoothing_selection") <- "GCV"
  }
  eta  <- as.numeric(stats::predict(fit, newdata = dat, type = "link"))
  deta <- num_deriv(times, eta)

  h_obs  <- hazard_from_S(times, S_obs)
  h_ext  <- hazard_from_S(times, S_ext)
  H_diff <- H_ext - H_obs
  evaluate <- function(tau) {
    w <- stats::plogis(eta / tau)
    dw <- w * (1 - w) * deta / tau
    base <- (1 - w) * h_obs + w * h_ext
    drift <- H_diff * dw
    h <- base + drift

    ok <- all(is.finite(h)) && all(abs(drift) <= base + 1e-12) &&
      all(h >= -1e-10) && all(diff(blend_curves(S_obs, S_ext, w)) <= 1e-12)
    list(pi = w, dpi = dw, tau = tau, eta = eta, ok = ok,
         hmin = min(h), scam = fit)
  }

  best <- evaluate(1)
  if (best$ok) return(best)
  lo <- 1
  while (lo < tau_max) {
    hi <- min(tau_max, lo * tau_step)
    if (hi <= lo) stop("Temperature search stalled. Increase tau_step.")
    best <- evaluate(hi)
    if (best$ok) break
    lo <- hi
  }
  if (!best$ok) stop("No feasible temperature found up to tau_max.")

  while (best$tau - lo > 1e-8 * best$tau) {
    mid <- lo + (best$tau - lo) / 2
    trial <- evaluate(mid)
    if (trial$ok) best <- trial else lo <- mid
  }
  best
}
