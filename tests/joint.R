library(survblendr)
joint <- survblendr:::joint_baseline
fixture <- function(n, result, selection, seed) {
  stopifnot(identical(seed,0L),identical(selection$baseline.hazard,1:2))
  list(list(latent=matrix(log(c(2,1)),dimnames=list(paste0("baseline.hazard:",2:1),NULL))),
       list(latent=setNames(log(c(3,4)),paste0("baseline.hazard:",1:2))))
}
stopifnot(isTRUE(all.equal(joint(NULL,2,2,NULL,fixture),matrix(1:4,2,byrow=TRUE))))
single <- function(n,result,selection,seed) {
  stopifnot(identical(seed,123L))
  list(list(latent=c("baseline.hazard:1"=0)),list(latent=c("baseline.hazard:1"=log(2))))
}
stopifnot(identical(dim(joint(NULL,1,2,123L,single)),c(2L,1L)))
fails <- function(sampler,pattern) {
  err <- tryCatch(joint(NULL,2,2,NULL,sampler),error=conditionMessage)
  stopifnot(is.character(err),grepl(pattern,err))
}
fails(function(...) stop("forced sampling failure"),"forced sampling failure")
fails(function(...) list(),"number of joint draws")
fails(function(...) rep(list(list(latent=c(1,2))),2),"mislabeled")
stopifnot(inherits(try(survblendr:::checked_seed(NA_integer_),silent=TRUE),"try-error"))
