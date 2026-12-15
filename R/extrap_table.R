survblendr_extrap_table <- function(fit, by = 1) {
  stopifnot(is.list(fit), !is.null(fit$time), !is.null(fit$S_blend))
  time <- as.numeric(fit$time)
  t0   <- if (!is.null(fit$t_obs)) fit$t_obs else min(time)

  stopifnot(length(by) == 1L, is.finite(by), by > 0)
  t_end <- if (ceiling(t0) > max(time)) max(time) else seq(ceiling(t0), max(time), by = by)
  getv <- function(v) {
    if (is.null(v)) return(rep(NA_real_, length(t_end)))
    stats::approx(time, as.numeric(v), xout = t_end, rule = 2)$y
  }

  S_bl <- getv(fit$S_blend)
  S_ob <- getv(fit$S_obs)
  S_ex <- getv(fit$S_ext)

  rmst_vec <- vapply(t_end, function(tt)
    rmst_numeric(time, as.numeric(fit$S_blend), t0 = t0, t_star = tt),
    numeric(1))

  out <- data.frame(
    time = t_end,
    S_blend = S_bl,
    S_obs   = S_ob,
    S_ext   = S_ex,
    RMST_blend = rmst_vec,
    check.names = FALSE
  )
  rownames(out) <- NULL
  out
}
