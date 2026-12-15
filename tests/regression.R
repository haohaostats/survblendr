library(survblendr)
stopifnot(formals(weight_fit_scam_tau)$J == 10,
          formals(survblendr_extrapolate)$scam_k == 10)
stopifnot(!any(c("tau_init", "tol") %in% names(formals(survblendr_extrapolate))))

reject_extra <- function(args) {
  msg <- tryCatch(do.call(survblendr_extrapolate, args), error = conditionMessage)
  stopifnot(is.character(msg), grepl("after scam_k", msg, ignore.case = TRUE))
}
reject_extra(list(tau_init = 1))
reject_extra(list(tol = -1e-10))
reject_extra(as.list(seq_len(15L)))
S <- c(1,.5,0)
stopifnot(rmst_numeric(0:2,S,0,2)==1, survblendr:::trapz(0:2,S)==1)

x <- c(0,1,3)
s <- c(1,.6,.2)
f <- list(time=x,t_obs=.5,S_obs=s,S_ext=s,S_blend=s)
ref <- .5*(.8+.6)/2 + 1.5*(.6+.3)/2
stopifnot(abs(rmst_numeric(x,s,.5,2.5)-ref)<1e-12)
r <- survblendr_summary_table(f,c(2.5,1,0,2.5))
single <- survblendr_summary_table(f,2.5)
annual <- survblendr_extrap_table(f,by=.5)
stopifnot(max(abs(r$RMST_blend-c(ref,.35,0,ref)))<1e-12,
          identical(single$RMST_blend,r$RMST_blend[1]),
          abs(annual$S_blend[annual$time==2.5]-.3)<1e-12,
          abs(annual$RMST_blend[annual$time==2.5]-ref)<1e-12)

t <- 0:25
a <- exp(-.1*t)
b <- exp(log(.1)*expm1(.08*t)/expm1(2))
w <- weight_fit_scam_tau(t,a,b)
stopifnot(abs(w$scam$model$z[1]-w$scam$model$z[2])<1e-12,
          diff(range(w$pi))<1e-5, w$ok)

a <- exp(-c(0,cumsum(c(rep(.01,10),rep(.3,10),rep(.002,5)))))
b <- exp(-.02*t)
run <- function(limit) weight_fit_scam_tau(t,a,b,J=4,tau_step=1.2,tau_max=limit)
w <- run(100)
stopifnot(w$ok, w$tau>1, w$tau<1.2^12, run(w$tau)$tau<=w$tau,
          inherits(try(run(1),silent=TRUE),"try-error"),
          max(diff(blend_curves(a,b,w$pi)))<=1e-12)
set.seed(23)
t <- 0:15
b <- exp(log(.2)*expm1(.08*t)/expm1(.08*15))
for(i in 1:5) a <- exp(-c(0,cumsum(exp(rnorm(15,-2,1.7)))))
w <- weight_fit_scam_tau(t,a,b,J=8,tau_step=1.2,tau_max=100)
stopifnot(w$ok,w$hmin>=-1e-10,max(diff(blend_curves(a,b,w$pi)))<=1e-12)
