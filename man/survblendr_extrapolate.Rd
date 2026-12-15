\name{survblendr_extrapolate}
\alias{survblendr_extrapolate}
\title{Extrapolate survival beyond observed follow-up}
\usage{
survblendr_extrapolate(
  df,
  t_obs,
  t_max,
  interval = 0.5,
  nsim_inla = 1000,
  nsim_ext = 1000,
  inla_threads = 1,
  anchor_t = t_max,
  anchor_mean_Sa = 0.1,
  anchor_ess = 50,
  anchor_type = c("beta", "fixed"),
  loggamma_mean = log(0.08),
  loggamma_sd = 0.5,
  scam_k = 10,
  ...,
  tau_max = 100,
  tau_step = 1.2,
  seed = NULL,
  smoothing = "REML_linearized",
  weight_anchor = c("tobs", "none")
)
}
\arguments{
\item{df}{Study data with follow-up \code{time} and event \code{status}
(1 for an event, 0 for censoring).}
\item{t_obs}{End of observed follow-up.}
\item{t_max}{Prediction horizon, later than \code{t_obs}.}
\item{interval}{Grid spacing in the same time units as follow-up.}
\item{nsim_inla, nsim_ext}{Numbers of draws for the study and external models.}
\item{inla_threads}{Number of threads used by INLA.}
\item{anchor_t}{Time of the external survival estimate.}
\item{anchor_mean_Sa}{Mean survival probability at the external anchor.}
\item{anchor_ess}{Effective sample size for the beta distribution.}
\item{anchor_type}{Use \code{"beta"} for an uncertain anchor or
\code{"fixed"} for a fixed survival probability.}
\item{loggamma_mean, loggamma_sd}{Mean and standard deviation of the
log Gompertz shape parameter.}
\item{scam_k}{Spline basis dimension.}
\item{...}{Unused. Additional unnamed arguments are rejected.}
\item{tau_max, tau_step}{Upper limit and multiplicative step for the
temperature search.}
\item{seed}{Optional random seed.}
\item{smoothing}{Use \code{"REML_linearized"} for one-step approximate
REML or \code{"GCV"} for generalized cross-validation.}
\item{weight_anchor}{\code{"tobs"}, \code{"none"}}
}
\description{
Fits a piecewise exponential model with INLA and combines its predictions
with a Gompertz curve calibrated to an external survival estimate.
}
\details{
Supply all arguments after \code{scam_k} by their full names.
}
\value{
A \code{survblendr_fit} object with prediction times (\code{time}),
survival estimates (\code{S_obs}, \code{S_ext}, \code{S_blend}),
final weights (\code{w}), fitting details (\code{weight}), the censored
study data (\code{train}), the cutoff (\code{t_obs}) and the external
anchor settings (\code{anchor}).
}
