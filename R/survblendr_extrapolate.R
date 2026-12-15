survblendr_extrapolate <- function(
    df, t_obs, t_max, interval = 0.5,
    nsim_inla = 1000, nsim_ext = 1000,
    inla_threads = 1,
    anchor_t = t_max,
    anchor_mean_Sa = 0.10, anchor_ess = 50,
    anchor_type = c("beta","fixed"),
    loggamma_mean = log(0.08), loggamma_sd = 0.5,
    scam_k = 10, ...,
    tau_max = 100, tau_step = 1.2, seed = NULL,
    smoothing = "REML_linearized",
    weight_anchor = c("tobs", "none")
) {

  if (...length() > 0L) {
    stop("Remove unused arguments. After scam_k, supply all options by name.")
  }
  smoothing <- .check_smoothing(smoothing)
  anchor_type <- match.arg(anchor_type)
  if (missing(weight_anchor)) weight_anchor <- weight_anchor[[1L]]
  stopifnot(is.character(weight_anchor), length(weight_anchor) == 1L,
            weight_anchor %in% c("tobs", "none"))

  if (!is.null(seed)) {
    seed <- checked_seed(seed)
    withr::local_seed(seed)
  }

  withr::local_envvar(c(
    OMP_NUM_THREADS      = "1",
    MKL_NUM_THREADS      = "1",
    OPENBLAS_NUM_THREADS = "1"
  ))

  stopifnot(anchor_t <= t_max, is.numeric(t_obs), length(t_obs) == 1L,
            is.finite(t_obs), t_obs > 0, t_obs < t_max)

  pem <- pem_fit_inla(
    df, t_obs = t_obs, t_max = t_max, interval = interval,
    nsim = nsim_inla, inla_threads = inla_threads,
    seed_draws = if (is.null(seed)) NULL else as.integer((as.double(seed) + 99) %% .Machine$integer.max + 1)
  )

  times      <- as.numeric(pem$time)
  S_obs_mean <- as.numeric(colMeans(pem$S_obs_draws))
  if (weight_anchor == "tobs") {
    nearest <- which.min(abs(times - t_obs))
    if (abs(times[nearest] - t_obs) <= 8 * .Machine$double.eps * abs(t_obs)) {
      times[nearest] <- t_obs
    } else {
      grid <- sort(c(times, t_obs))
      S_obs_mean <- stats::approx(times, S_obs_mean, xout = grid)$y
      times <- grid
    }
  }

  ext <- draw_ext_gompertz(
    times,
    t_a = anchor_t, S_a_mean = anchor_mean_Sa, ess_Sa = anchor_ess,
    loggamma_mean = loggamma_mean, loggamma_sd = loggamma_sd,
    nsim = nsim_ext, anchor_type = anchor_type
  )
  S_ext_mean <- as.numeric(colMeans(ext$S_ext_draws))

  wfit <- weight_fit_scam_tau(
    times, S_obs = S_obs_mean, S_ext = S_ext_mean,
    J = scam_k, tau_step = tau_step, tau_max = tau_max, smoothing = smoothing
  )
  if (weight_anchor == "tobs") {
    wfit <- .cutoff_weight(times, S_obs_mean, S_ext_mean, t_obs, fit = wfit)
  }
  w <- wfit$pi
  S_blend <- blend_curves(S_obs_mean, S_ext_mean, w)

  structure(list(
    time    = times,
    S_obs   = S_obs_mean,
    S_ext   = S_ext_mean,
    S_blend = S_blend,
    w       = w,
    weight  = wfit,
    weight_anchor = weight_anchor,
    train   = pem$train,
    t_obs   = t_obs,
    anchor  = list(t = anchor_t, S_mean = anchor_mean_Sa, ess = anchor_ess, type = anchor_type)
  ), class = "survblendr_fit")
}
