pem_fit_inla <- function(df, t_obs, t_max, interval = 1,
                         nsim = 2000, inla_threads = 1,
                         seed_draws = NULL) {
  if (!is.null(seed_draws)) {
    seed_draws <- checked_seed(seed_draws)
    withr::local_seed(seed_draws)
  }
  stopifnot(length(nsim) == 1L, is.finite(nsim), nsim > 0, nsim == as.integer(nsim))
  train <- df
  train$status[train$time > t_obs] <- 0L
  train$time[train$time > t_obs]   <- t_obs
  train$time[!is.finite(train$time)] <- t_obs
  train$time <- pmax(train$time, tiny_time)

  if (sum(train$status == 1L) == 0L)
    stop("No events before t_obs; cannot estimate short-term baseline hazard.")

  stopifnot(t_max > 0, interval > 0, (t_max %% interval) == 0)
  cutpoints <- seq(0, t_max, by = interval)

  p <- INLA::inla.coxph(
    INLA::inla.surv(time, status) ~ -1,
    data = train,
    control.hazard = list(
      constr = FALSE,
      cutpoints = cutpoints,
      model = "rw1",
      hyper = list(prec = list(prior = "loggamma", param = c(0.01, 0.01))),
      scale.model = TRUE
    )
  )

  if (!is.numeric(p$E) || length(p$E) != nrow(p$data) ||
      any(!is.finite(p$E)) || any(p$E < 0)) {
    stop("Invalid exposure times in the expanded survival data.")
  }

  old_threads <- INLA::inla.getOption("num.threads")
  on.exit(INLA::inla.setOption(num.threads = old_threads), add = TRUE)
  INLA::inla.setOption(num.threads = inla_threads)

  m <- INLA::inla(
    p$formula, family = p$family, E = p$E,
    data = c(as.list(p$data), p$data.list),
    control.compute = list(config = TRUE, dic = TRUE),
    control.fixed = list(mean = 0, prec = 1/1000)
  )

  sbh <- m$summary.random$baseline.hazard
  if (is.null(sbh)) stop("INLA: baseline.hazard summary missing; check control.hazard.")

  K_expected <- length(cutpoints) - 1L

  if (!(nrow(sbh) %in% c(K_expected, K_expected + 1L))) stop("Baseline segments mismatch.")
  H0_mat <- joint_baseline(m, K_expected, nsim, seed_draws) * interval
  if (K_expected > 1L) {
    for (k in 2:K_expected) H0_mat[, k] <- H0_mat[, k] + H0_mat[, k - 1L]
  }
  S_obs_draws <- cbind(1, exp(-H0_mat))
  tt <- seq(0, by = interval, length.out = ncol(S_obs_draws))
  list(time = tt, S_obs_draws = S_obs_draws, train = train,
       inla = list(model = m, cutpoints = cutpoints))
}
checked_seed <- function(x) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0 ||
      x > .Machine$integer.max || x != floor(x))
    stop("Seed must be a nonnegative integer within the R integer range.")
  as.integer(x)
}

joint_baseline <- function(model, K, n, seed, sampler = INLA::inla.posterior.sample) {
  draws <- sampler(n = n, result = model,
                   selection = list(baseline.hazard = seq_len(K)),
                   seed = if (is.null(seed)) 0L else seed)
  if (length(draws) != n) stop("INLA returned an unexpected number of joint draws.")
  expected <- paste0("baseline.hazard:", seq_len(K))
  log_h <- vapply(draws, function(d) {
    x <- d$latent
    labels <- if (is.matrix(x)) rownames(x) else names(x)
    idx <- match(expected, labels)
    if (length(x) != K || anyNA(idx) || any(!is.finite(x)))
      stop("INLA joint draw has missing, mislabeled or non-finite baseline segments.")
    as.numeric(x[idx])
  }, numeric(K))
  matrix(exp(log_h), nrow = n, ncol = K, byrow = TRUE)
}
