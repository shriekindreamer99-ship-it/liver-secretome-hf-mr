root <- Sys.getenv("STAGE2_WORK", "work/c2")
out <- Sys.getenv("STAGE2_OUTPUT", "outputs")
args <- commandArgs(trailingOnly=TRUE)
gene <- args[1]
stem <- tolower(gene)
coloc_only <- "--coloc-only" %in% args
d <- if(!coloc_only) read.csv(file.path(root,paste0(stem,"_instruments.csv")),na.strings=c("","NA")) else NULL
coloc_rows <- if (gene!="HP") read.csv(file.path(root,paste0(stem,"_coloc_input.csv")),na.strings=c("","NA")) else NULL
power <- function(effect_over_se) {
  critical <- qnorm(.975)
  pnorm(-critical - effect_over_se) + pnorm(effect_over_se - critical)
}
mde_over_se <- uniroot(function(x) power(x) - .8, c(0,10), tol=1e-12)$root

ivw <- function(x, R) {
  idx <- x$index
  yr <- x$by
  xr <- x$bx
  k <- length(xr)
  R <- R[idx,idx,drop=FALSE]
  Vy <- outer(x$sy, x$sy)*R
  stopifnot(k>0L, min(eigen(R,symmetric=TRUE,only.values=TRUE)$values)>1e-9)
  l <- chol(Vy)
  weighted_x <- forwardsolve(t(l),xr)
  weighted_y <- forwardsolve(t(l),yr)
  strength <- sum(weighted_x^2)
  b <- sum(weighted_x*weighted_y)/strength
  q <- sum((weighted_y-b*weighted_x)^2)
  phi <- if (k>3L) max(1,q/(k-1L)) else 1
  se <- sqrt(phi/strength)
  z <- qnorm(.975)
  stopifnot(isTRUE(all.equal(as.numeric(crossprod(xr, solve(Vy,yr))/crossprod(xr,solve(Vy,xr))),b)))
  c(beta=b,se=se,ci_low=b-z*se,ci_high=b+z*se,p=2*pnorm(abs(b/se),lower.tail=FALSE),
    Q=q,Q_df=k-1,Q_p=if(k>1L) pchisq(q,k-1,lower.tail=FALSE) else NA,phi=phi)
}

run_ivw <- function(id) {
  parts <- strsplit(id,"::",fixed=TRUE)[[1]]
  x <- d[d$platform==parts[1]&d$model==parts[2]&d$outcome==parts[3],]
  x <- x[order(x$index),]
  stopifnot(length(unique(x$assay))==1)
  y <- x[x$status=="retained",]
  r2 <- NA_real_
  status <- if (nrow(y)) "estimated" else "no_harmonized_instrument"
  result <- setNames(rep(NA_real_,9),c("beta","se","ci_low","ci_high","p","Q","Q_df","Q_p","phi"))
  if (nrow(y)) {
    stopifnot(all(seq_len(nrow(x))==x$index))
    R <- as.matrix(read.csv(file.path(root,paste0(gene,"_",parts[1],"_",parts[2],"_R.csv")),header=FALSE))
    stopifnot(nrow(R)==nrow(x))
    R_matched <- R[y$index,y$index,drop=FALSE]
    if (gene!="HP") {
      standardized_bx <- y$bx * sqrt(2*y$maf*(1-y$maf))
      r2 <- as.numeric(crossprod(standardized_bx, solve(R_matched,standardized_bx)))
      if (!is.finite(r2) || r2<=0 || r2>=1) {
        status <- "estimated_R2_out_of_bounds"
        r2 <- NA_real_
      }
    }
    result <- ivw(y,if(parts[2]=="strict") diag(nrow(R)) else R)
  }
  method <- if (!nrow(y)) "unavailable" else if (nrow(y)==1L) "Wald_ratio" else if (parts[2]=="broad") "generalized_IVW" else "IVW"
  data.frame(gene=gene,platform=parts[1], assay=x$assay[1], model=parts[2], outcome=parts[3],
             k_frozen=sum(x$index>0),k=nrow(y),method=method,status=status,estimated_exposure_r2=r2,
             mde_80pct_alpha_05=if (gene=="HP") NA_real_ else unname(mde_over_se*result["se"]),as.list(result))
}

run_robust <- function(x) {
  x <- x[x$status=="retained" & x$model=="strict",]
  if(nrow(x)<3) return(NULL)
  parameters <- TwoSampleMR::default_parameters()
  parameters$nboot <- 10000L
  median <- TwoSampleMR::mr_weighted_median(x$bx,x$by,x$sx,x$sy,parameters)
  egger <- TwoSampleMR::mr_egger_regression(x$bx,x$by,x$sx,x$sy,parameters)
  median_critical <- qnorm(.975)
  egger_critical <- qt(.975,df=nrow(x)-2L)
  data.frame(gene=gene,platform=x$platform[1],assay=x$assay[1],outcome=x$outcome[1],model=x$model[1],
             k=nrow(x),method=c("weighted_median","MR_Egger"),
             beta=c(median$b,egger$b),se=c(median$se,egger$se),
             ci_low=c(median$b-median_critical*median$se,egger$b-egger_critical*egger$se),
             ci_high=c(median$b+median_critical*median$se,egger$b+egger_critical*egger$se),
             p=c(median$pval,egger$pval),intercept=c(NA,egger$b_i),
             intercept_se=c(NA,egger$se_i),intercept_p=c(NA,egger$pval_i))
}

run_coloc <- function(id) {
  parts <- strsplit(id,"::",fixed=TRUE)[[1]]
  x <- coloc_rows[coloc_rows$platform==parts[1]&coloc_rows$outcome==parts[2],]
  stopifnot(!anyDuplicated(x$snp),length(unique(x$center))==1L,length(unique(x$assay))==1L)
  if (nrow(x)<100L) return(data.frame(gene=gene,platform=parts[1],assay=x$assay[1],outcome=parts[2],
                                    center=x$center[1],radius_bp=500000,n_snps=nrow(x),pp_h0=NA,
                                    pp_h1=NA,pp_h2=NA,pp_h3=NA,pp_h4=NA,passes=NA,
                                    top_shared_candidate=NA,exposure_region_max_neg_log10_p=NA,outcome_region_min_p=NA))
  d1 <- list(snp=x$snp,beta=x$bx,varbeta=x$sx^2,MAF=x$maf_x,sdY=1,type="quant")
  d2 <- list(snp=x$snp,beta=x$by,varbeta=x$sy^2,MAF=x$maf_y)
  if (parts[2]=="lv_mass") {
    d2$type <- "quant"
    d2$sdY <- 1
  } else {
    d2$type <- "cc"
    d2$s <- if(parts[2]=="hermes") 139533/1708342 else 37653/500348
  }
  result <- coloc::coloc.abf(d1,d2,p1=1e-4,p2=1e-4,p12=1e-5)
  pp <- result$summary
  stopifnot(isTRUE(all.equal(sum(pp[-1]),1)))
  rank <- order(result$results$SNP.PP.H4,decreasing=TRUE)[1]
  data.frame(gene=gene,platform=parts[1], assay=x$assay[1],outcome=parts[2], center=x$center[1],radius_bp=500000,
             n_snps=unname(pp[1]),pp_h0=unname(pp[2]),pp_h1=unname(pp[3]),pp_h2=unname(pp[4]),
             pp_h3=unname(pp[5]),pp_h4=unname(pp[6]),passes=unname(pp[6]>0.8),
             top_shared_candidate=result$results$snp[rank],
             exposure_region_max_neg_log10_p=-(log(2)+pnorm(max(abs(x$bx/x$sx)),lower.tail=FALSE,log.p=TRUE))/log(10),
             outcome_region_min_p=2*pnorm(max(abs(x$by/x$sy)),lower.tail=FALSE))
}

iv <- if(!coloc_only) do.call(rbind,lapply(unique(paste(d$platform,d$model,d$outcome,sep="::")),run_ivw)) else NULL
set.seed(20261203L)
co <- if(gene!="HP") do.call(rbind,lapply(unique(paste(coloc_rows$platform,coloc_rows$outcome,sep="::")),run_coloc)) else NULL
am <- if(gene!="HP" && !coloc_only) do.call(rbind,lapply(split(d,interaction(d$platform,d$outcome,drop=TRUE)),run_robust)) else NULL
if(!is.null(iv)) write.csv(iv,file.path(out,paste0("c2_",stem,"_ivw.csv")),row.names=FALSE,na="")
if(!is.null(co)) write.csv(co,file.path(out,paste0("c2_",stem,"_coloc.csv")),row.names=FALSE,na="")
if(!is.null(am)) write.csv(am,file.path(out,paste0("c2_",stem,"_robust.csv")),row.names=FALSE,na="")
if(!is.null(iv)) print(iv[,c("platform","model","outcome","k","beta","p","Q_p")])
if(!is.null(co)) print(co[,c("platform","outcome","n_snps","pp_h3","pp_h4")])
