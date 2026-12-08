suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
})
root <- "work/b1"
p <- default_parameters()
p$nboot <- 10000L

joint_f <- function(beta, se, R){
  if (!length(beta) || any(!is.finite(R))) return(NA_real_)
  if (min(eigen(R, symmetric=TRUE, only.values=TRUE)$values) <= 0) return(NA_real_)
  z <- beta/se
  drop(crossprod(z,solve(R,z)))/length(z)
}

estimate <- function(kind) {
  h <- fread(file.path(root,paste0(kind,"_harmonized.tsv")),na.strings=c("","NA","nan"))
  d <- h[harmonization=="retained"]
  k <- nrow(d)
  ld <- fread(file.path(root,paste0(kind,"_ld_pairs.tsv")),na.strings=c("","NA","nan"))
  ids <- sort(d$variant_key,method="radix")
  pair_idx <- data.table(id1=rep(ids,each=k),id2=rep(ids,times=k))
  d <- d[match(ids,variant_key)]
  mat <- ld[pair_idx,on=.(id1,id2)]
  stopifnot(nrow(mat)==k*k, identical(as.character(mat$id1),rep(ids,each=k)),
            identical(as.character(mat$id2),rep(ids,times=k)))
  R_eur <- matrix(mat$r_eur,k,k,byrow=TRUE)
  R_fin <- matrix(mat$r_fin,k,k,byrow=TRUE)
  max_ld <- function(R) if (nrow(R)<2L) 0 else if (any(!is.finite(R))) NA_real_ else max(R[upper.tri(R)]^2)
  f_eur <- joint_f(d$beta,d$se,R_eur)
  f_fin <- joint_f(d$beta,d$se,R_fin)
  single_F <- (d$beta/d$se)^2
  if (k) stopifnot(all(single_F>10),isTRUE(all.equal(d$f_marginal,single_F,tolerance=1e-12)))
  set.seed(20261202)
  methods <- list(IVW=mr_ivw, Weighted_median=mr_weighted_median, MR_Egger=mr_egger_regression, Wald_ratio=mr_wald_ratio)
  mins <- c(IVW=2L,Weighted_median=3L,MR_Egger=3L,Wald_ratio=1L)
  estimates <- rbindlist(lapply(names(methods),function(method){
    active <- if (method=="Wald_ratio") k==1L else k>=mins[[method]]
    result <- if (active) methods[[method]](d$beta,d$outcome_beta,d$se,d$outcome_se,p) else list()
    grab <- function(key) if (is.null(result[[key]])) NA_real_ else as.numeric(result[[key]])
    b <- grab("b")
    s <- grab("se")
    pv <- grab("pval")
    status <- if (is.finite(b)&&is.finite(s)&&is.finite(pv)) "estimated" else if (active) "model_not_estimable" else "not_applicable_for_k"
    crit <- if (active && method=="MR_Egger") qt(0.975,k-2L) else qnorm(0.975)
    data.table(exposure=kind,outcome="GCST90797578",method=method,status=status,k=k,
               beta=b,se=s,ci_low=b-crit*s,ci_high=b+crit*s,p=pv,
               Q=grab("Q"),Q_df=grab("Q_df"),Q_p=grab("Q_pval"),
               egger_intercept=grab("b_i"),egger_intercept_se=grab("se_i"),
               egger_intercept_p=grab("pval_i"),
               min_marginal_F=if(k) min(single_F) else NA_real_,
               mean_marginal_F=if(k) mean(single_F) else NA_real_,
               joint_F_EUR=f_eur,joint_F_FIN=if(kind=="nafld") f_fin else NA_real_)
  }))
  iv <- estimates[method=="IVW"]
  wm <- estimates[method=="Weighted_median"]
  eval <- iv$status=="estimated" && wm$status=="estimated"
  passed <- eval && iv$p<0.05 && sign(iv$beta)==sign(wm$beta) && sign(iv$beta)!=0
  strength_ok <- k>=3L && is.finite(f_eur) && f_eur>=10
  ds <- data.table(exposure=kind,k_pre_harmonization=nrow(h),k=k,
                   marginal_F_min=if(k) min(single_F) else NA_real_,
                   marginal_F_mean=if(k) mean(single_F) else NA_real_,
                   joint_F_EUR=f_eur,joint_F_FIN=if(kind=="nafld") f_fin else NA_real_,
                   max_R2_EUR=max_ld(R_eur),max_R2_FIN=if(kind=="nafld") max_ld(R_fin) else NA_real_,
                   ivw_p=iv$p,ivw_beta=iv$beta,wm_beta=wm$beta,
                   gate=if(kind=="nafld" && !strength_ok) "indeterminate" else if (iv$status!="estimated") "indeterminate"
                        else if (iv$p>=0.05) "fail" else if (!eval) "indeterminate"
                        else if (passed) "pass" else "fail")
  list(estimates=estimates, decision=ds, variants=h)
}
res <- lapply(c("haas","nafld"),estimate)
gate <- rbindlist(lapply(res,`[[`,"decision"))
haas <- gate[exposure=="haas",gate]
backup <- gate[exposure=="nafld",gate]
b2 <- if (haas=="indeterminate") "Haas indeterminate: no B2 conclusion" else if (haas=="fail") "no_signal" else if (backup=="indeterminate") "pause_exploratory" else if (backup=="fail") "no_signal" else "retain_liver_axis"
fwrite(rbindlist(lapply(res,`[[`,"estimates")),"outputs/gate_univariable.csv",na="NA")
fwrite(rbindlist(lapply(res,`[[`,"variants"),fill=TRUE),"outputs/gate_instruments.csv",na="NA")
fwrite(cbind(gate,b2_decision=b2),"work/b1/b2.tsv",sep="\t",na="NA")
print(gate)
cat("B2:",b2,"TwoSampleMR",as.character(packageVersion("TwoSampleMR")),"\n")
