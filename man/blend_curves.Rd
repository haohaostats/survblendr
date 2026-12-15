\name{blend_curves}
\alias{blend_curves}
\title{Blend two survival curves on the cumulative-hazard scale}
\usage{
blend_curves(S_obs, S_ext, w)
}
\arguments{
\item{S_obs}{Observed-side survival.}

\item{S_ext}{External-side survival.}

\item{w}{External weights between zero and one, one per time point.}
}
\value{
A numeric vector of blended survival probabilities on the supplied grid.
}
\description{
Blend two survival curves on the cumulative-hazard scale
}
