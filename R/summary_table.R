survblendr_summary_table <- function(fit, years) {
  stopifnot(all(c("time","S_obs","S_ext","S_blend") %in% names(fit)))

  times <- as.numeric(fit$time)
  Sobs  <- pmin(pmax(as.numeric(fit$S_obs),   0), 1)
  Sext  <- pmin(pmax(as.numeric(fit$S_ext),   0), 1)
  Sbl   <- pmin(pmax(as.numeric(fit$S_blend), 0), 1)

  t0 <- if (!is.null(fit$t_obs)) fit$t_obs else min(times)

  s_at <- function(S, tt) {
    vals <- stats::approx(times, S, xout = tt, rule = 2)$y
    pmin(pmax(vals, 0), 1)
  }

  years <- as.numeric(years)
  areas <- function(S) {
    vapply(years, function(tt) rmst_numeric(times, S, t0, tt), numeric(1))
  }

  data.frame(
    time = years,
    S_obs = s_at(Sobs, years),
    S_ext = s_at(Sext, years),
    S_blend = s_at(Sbl, years),
    RMST_obs = areas(Sobs),
    RMST_ext = areas(Sext),
    RMST_blend = areas(Sbl),
    row.names = NULL, check.names = FALSE
  )
}
