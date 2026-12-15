\name{plot_curves}
\alias{plot_curves}
\title{Plot blended vs components with extrapolation marker (+ KM step; seamless at t0)}
\usage{
plot_curves(
  fit,
  add_true = NULL,
  t0 = NULL,
  shade_extrap = TRUE,
  t0_color = "#B22222",
  t0_linetype = "longdash",
  t0_linewidth = 1.8,
  t0_label = "Extrapolation starts",
  show_t0_label = TRUE
)
}
\arguments{
\item{fit}{object from \code{\link[=survblendr_extrapolate]{survblendr_extrapolate()}}, must contain $time, $S_obs, $S_ext, $S_blend;
if \code{fit$train} has \code{time}/\code{status}, a KM curve is added automatically.}

\item{add_true}{optional numeric vector (same length as \code{fit$time}) for simulations.}

\item{t0}{optional; if NULL, inferred from \code{fit$t_obs} or max(fit$train$time).}

\item{shade_extrap}{logical; shade t >= t0.}
}
\description{
Shows Kaplan–Meier (step), Cox(PEM), External(Gompertz) and Blended(Spline).
For Cox/External, draw solid up to t0 and dashed from t0 onward, with no visual gap.
}
