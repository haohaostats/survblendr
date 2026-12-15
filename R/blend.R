blend_curves <- function(S_obs, S_ext, w) {
  stopifnot(length(S_obs) == length(S_ext), length(w) == length(S_obs))
  S_obs^(1 - w) * S_ext^w
}
