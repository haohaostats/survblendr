![survblendr — Survival curves from the demo, with extrapolation from year 10 to year 25](man/figures/survblendr.png)

**survblendr** estimates survival beyond observed follow-up. The curve follows a piecewise exponential model fitted to the study data through the observation cutoff. After the cutoff, a monotone spline guides the transition toward a Gompertz model anchored to an external survival estimate.

[MIT license](LICENSE.md)

## Installation

Run these commands in R to install INLA and survblendr.

```r
install.packages("remotes")
install.packages(
  "INLA",
  repos = c(CRAN = "https://cloud.r-project.org",
            INLA = "https://inla.r-inla-download.org/R/stable")
)
remotes::install_github("haohaostats/survblendr")
```

## Quick start

The demo follows 2,000 simulated participants for up to 10 years. We project survival to year 25 using an external estimate of 3.5% survival at that time.

```r
library(survblendr)
data(survblendr_demo)

fit <- survblendr_extrapolate(
  survblendr_demo,
  t_obs = 10, t_max = 25, interval = 1,
  anchor_t = 25, anchor_mean_Sa = 0.035,
  weight_anchor = "tobs",
  nsim_inla = 2000, nsim_ext = 2000,
  inla_threads = 1, seed = 20240901
)

plot_curves(fit)
survblendr_summary_table(fit, years = c(10, 15, 20, 25))
```

## Example results

The model estimates **2.9% survival at year 25**. The 3.5% anchor applies to the external curve, so the blended estimate can differ.

| Year | PEM survival | Gompertz survival | Blended survival | Blended RMST (years) |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 0.241 | 0.535 | 0.241 | 0.000 |
| 15 | 0.070 | 0.317 | 0.091 | 0.720 |
| 20 | 0.032 | 0.138 | 0.066 | 1.103 |
| 25 | 0.020 | 0.035 | 0.029 | 1.344 |

Restricted mean survival time (RMST) here measures the area under the survival curve from year 10 to the indicated year. The blended curve gives **1.344 years** over the 15-year extrapolation period.
