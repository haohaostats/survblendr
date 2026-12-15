rmst_numeric <- function(times, S, t0, t_star) {
  if (t_star <= t0) return(0)
  stopifnot(is.numeric(times), length(times) == length(S))
  stopifnot(all(diff(times) > 0))

  S <- pmin(pmax(S, 0), 1)

  s_at <- function(x, y, x0) stats::approx(x, y, xout = x0, rule = 2)$y

  inside <- times > t0 & times < t_star
  x2 <- c(t0, times[inside], t_star)
  y2 <- c(s_at(times, S, t0), S[inside], s_at(times, S, t_star))

  y2 <- pmin(pmax(y2, 0), 1)

  trapz(x2, y2)
}
