\name{weight_fit_scam_tau}
\alias{weight_fit_scam_tau}
\title{Fit a monotone spline to two survival curves}
\usage{
weight_fit_scam_tau(
  times,
  S_obs,
  S_ext,
  J = 10,
  tau_step = 1.5,
  tau_max = 1e+06,
  smoothing = "REML_linearized"
)
}
\arguments{
\item{smoothing}{'REML_linearized' (default) or 'GCV'. The former uses a GCV
pilot, Gaussian REML on the linearized model and a fixed-penalty SCAM
refit. This is an approximation. At a constant optimum the penalty is
unidentified and the pilot is retained.}

\item{times}{Numeric grid (strictly increasing).}

\item{S_obs}{Numeric mean observed-side survival on \code{times}.}

\item{S_ext}{Numeric mean external-side survival on \code{times}.}

\item{J}{Basis dimension for \code{s(..., bs="mpi")}. Default 10.}

\item{tau_step}{Multiplicative step for temperature. Default 1.5.}

\item{tau_max}{Max temperature. Default 1e6.}
}
\value{
A list containing the preliminary weights (\code{pi}), their derivatives
(\code{dpi}), the selected temperature (\code{tau}), the fitted values
(\code{eta}), the minimum estimated hazard (\code{hmin}), the grid check
result (\code{ok}) and the spline fit (\code{scam}).
}
\description{
Fits a monotone spline and selects a temperature on the supplied grid.
The function stops if no feasible temperature is found up to \code{tau_max}.
Use \code{\link{survblendr_extrapolate}} for the final survival predictions.
}
