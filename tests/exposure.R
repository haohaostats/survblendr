library(survblendr)
data(survblendr_demo)

check_exposure <- function(dt) {
  d <- survblendr_demo
  ends <- seq(dt, 10, by = dt)
  exposure <- vapply(ends, function(b) {
    sum(pmin(dt, pmax(0, d$time - (b - dt))))
  }, numeric(1))
  deaths <- vapply(ends, function(b) {
    sum(d$status == 1 & d$time > b - dt & d$time <= b)
  }, numeric(1))
  stopifnot(abs(sum(exposure) - sum(d$time)) < 1e-7,
            sum(deaths) == sum(d$status))
  reference <- exp(-sum(dt * deaths / exposure))
  fit <- pem_fit_inla(d, 10, 12, interval = dt, nsim = 500,
                      inla_threads = 1, seed_draws = 20241001L)
  estimate <- mean(fit$S_obs_draws[, fit$time == 10])
  stopifnot(abs(estimate - reference) < 0.01)
  estimate
}

s10 <- vapply(c(0.5, 1), check_exposure, numeric(1))
stopifnot(abs(diff(s10)) < 0.01)
