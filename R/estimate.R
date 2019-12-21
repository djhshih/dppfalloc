estimate.dppfalloc_mcmc <- function(object, pars, ...) {
  # estimate \hat{Z} = arg min_Z || E[ Z Z^\top \mid X ] - Z Z^\top ||^2
  zzts <- lapply(object, function(s) s$Z %*% t(s$Z));
  zzt.post.mean <- Reduce('+', zzts);
  norms <- unlist(lapply(zzts, function(zzt) norm(zzt.post.mean - zzt, "F")));
  idx <- which.min(norms);
  object[[idx]]
}
