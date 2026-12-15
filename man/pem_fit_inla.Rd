\name{pem_fit_inla}
\alias{pem_fit_inla}
\title{Piecewise-Exponential (PEM) short-term fit via INLA}
\usage{
pem_fit_inla(
  df,
  t_obs,
  t_max,
  interval = 1,
  nsim = 2000,
  inla_threads = 1,
  seed_draws = NULL
)
}
\arguments{
\item{df}{Data frame with columns \code{time}, \code{status}.}

\item{t_obs}{Administrative cut at observation horizon.}

\item{t_max}{Maximum time grid for posterior survival.}

\item{interval}{Grid step (must divide \code{t_max}).}

\item{nsim}{Number of joint posterior draws. Sampling or segment errors stop the fit.}

\item{seed_draws}{Optional nonnegative integer. Use a positive integer for repeatability.
With \code{NULL} or 0, INLA chooses its own sampling seed.}

\item{inla_threads}{Integer threads for INLA (passed to \code{INLA::inla.setOption}).}
}
\value{
List with \code{time}, \code{S_obs_draws}, \code{train}, \code{inla}.
}
\description{
Fits a baseline hazard with \code{inla.coxph(..., control.hazard = list(model="rw1"))}
on administratively truncated data (at \code{t_obs}). The Poisson likelihood
uses each subject's actual time at risk in each interval as exposure.
The function integrates each posterior hazard draw over the prediction grid
to obtain survival probabilities.
}
