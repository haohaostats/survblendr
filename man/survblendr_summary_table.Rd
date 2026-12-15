\name{survblendr_summary_table}
\alias{survblendr_summary_table}
\title{Summarize survival and extrapolation RMST at target times}
\usage{
survblendr_summary_table(fit, years)
}
\arguments{
\item{fit}{A list returned by \code{\link[=survblendr_extrapolate]{survblendr_extrapolate()}}.}

\item{years}{Numeric vector of target times (e.g., \code{10:25}).}
}
\value{
A data.frame with columns:
\verb{time, S_obs, S_ext, S_blend, RMST_obs, RMST_ext, RMST_blend}.
}
\description{
Returns \code{S_obs}, \code{S_ext}, \code{S_blend} and \strong{extrapolation RMST} for each
requested time in \code{years}. Extrapolation RMST is defined as
\eqn{\int_{t_{\mathrm{obs}}}^{t} S(u)\,du}. For \code{years} below \code{t_obs},
RMST is 0 by definition.

RMST uses all fitted grid points between linearly interpolated endpoints.
}
