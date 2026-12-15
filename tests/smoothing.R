library(survblendr)
stopifnot(formals(survblendr_extrapolate)$smoothing=="REML_linearized",
          formals(weight_fit_scam_tau)$smoothing=="REML_linearized")
t <- 0:25
a <- exp(-0.02*t^1.6)
b <- exp(-0.05*t)
g <- weight_fit_scam_tau(t,a,b,smoothing="GCV")
r <- weight_fit_scam_tau(t,a,b)
stopifnot(identical(attr(g$scam,"smoothing_selection"),"GCV"),
          identical(attr(r$scam,"smoothing_selection"),"One-step linearized REML"))
for(w in list(g,r)) {
  stopifnot(w$ok,w$hmin >= -1e-10,all(diff(w$pi)>=-1e-10),
            max(diff(blend_curves(a,b,w$pi)))<=1e-12)
}
stopifnot(inherits(try(weight_fit_scam_tau(t,a,b,smoothing="REML"),silent=TRUE),"try-error"))
flat <- weight_fit_scam_tau(t,exp(-.1*t),exp(log(.1)*expm1(.08*t)/expm1(2)))
stopifnot(attr(flat$scam,"smoothing_selection")=="Constant boundary",
          diff(range(flat$pi))<1e-5)

set.seed(137)
D <- matrix(rnorm(120*6),120,6)
P <- crossprod(diff(diag(6)))
y <- drop(3+D%*%c(1,2,2,2.5,2.7,3)+rnorm(120))
ref <- mgcv::gam(y~D,paraPen=list(D=list(P)),method="REML")
rho <- survblendr:::.working_reml(y,D,P)
stopifnot(abs(rho-log(ref$sp))<1e-3)
