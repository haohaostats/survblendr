\name{survblendr_extrap_table}
\alias{survblendr_extrap_table}
\title{Extrapolation summary table (annual survival and RMST)}
\usage{
survblendr_extrap_table(fit, by = 1)
}
\arguments{
\item{fit}{A list returned by \code{\link[=survblendr_extrapolate]{survblendr_extrapolate()}}.}

\item{by}{Step size for reporting (time units). Default 1 (yearly).}
}
\value{
A \code{data.frame} with columns:
\itemize{
\item \code{time}: reporting time points (>= \code{t_obs}).
\item \code{S_blend}: blended survival at \code{time}.
\item \code{S_obs}, \code{S_ext}: component survivals (for reference).
\item \code{RMST_blend}: integral of blended survival on \verb{[t_obs, time]}.
}
}
\description{
Produce a tidy table over the \strong{extrapolation window} (from \code{t_obs}
to the end of the grid), reporting the blended survival at each whole
year and the RMST of the blended curve from \code{t_obs} up to that year.
}
\details{
Survival values are linearly interpolated on the fitted time grid.
}
