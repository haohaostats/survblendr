library(survblendr)
stopifnot(identical(eval(formals(survblendr_extrapolate)$weight_anchor),
                    c("tobs", "none")))
t <- 0:25
a <- exp(-0.1*t)
b <- exp(-0.06*t)
z <- survblendr:::.cutoff_weight(t,a,b,10)
stopifnot(z$ok,all(z$pi[1:11]==0),all(z$dpi[1:11]==0),
          all(diff(z$pi)>=-1e-12),tail(z$pi,1)>0,z$scale==1)
a <- exp(-pmin(t,10)*.25-pmax(0,t-10)*.005)
z <- survblendr:::.cutoff_weight(t,a,b,10)
stopifnot(z$ok,z$scale>0,z$scale<1,all(diff(blend_curves(a,b,z$pi))<=1e-12))
a <- exp(-pmin(t,10)*.25)
z <- survblendr:::.cutoff_weight(t,a,b,10)
stopifnot(z$ok,z$scale==0,all(z$pi==0))
for(cut in c(0,25,26,Inf,NA_real_)) {
  stopifnot(inherits(try(survblendr_extrapolate(data.frame(),cut,25),silent=TRUE),"try-error"))
}
data(survblendr_demo)
f <- survblendr_extrapolate(survblendr_demo,9.75,25,interval=1,nsim_inla=100,nsim_ext=100,seed=123)
stopifnot(identical(f$weight_anchor,"tobs"),
          sum(f$time==9.75)==1, all(f$w[f$time<=9.75]==0),
          all(f$S_blend[f$time<=9.75]==f$S_obs[f$time<=9.75]),
          max(diff(f$S_blend))<=1e-12, identical(f$w,f$weight$pi))
for (mode in list("other","n","",NA_character_,NULL,c("none","tobs"),c("tobs","none"))) {
  msg <- tryCatch(survblendr_extrapolate(data.frame(),10,25,weight_anchor=mode),
                  error=conditionMessage)
  stopifnot(is.character(msg),grepl("weight_anchor",msg,fixed=TRUE))
}
g <- survblendr_extrapolate(survblendr_demo,9.75,25,interval=1,nsim_inla=100,
                           nsim_ext=100,seed=123,weight_anchor="none")
ref <- weight_fit_scam_tau(g$time,g$S_obs,g$S_ext,tau_step=1.2,tau_max=100)
stopifnot(identical(g$weight_anchor,"none"),all(g$time==0:25),
          isTRUE(all.equal(g$w,ref$pi)),identical(g$w,g$weight$pi),
          isTRUE(all.equal(g$S_blend,blend_curves(g$S_obs,g$S_ext,ref$pi))),
          max(diff(g$S_blend))<=1e-12)
