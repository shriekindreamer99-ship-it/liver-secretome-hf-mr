gene <- commandArgs(trailingOnly=TRUE)[1]
stem <- tolower(gene)
input <- read.csv(file.path("work/c2",paste0(stem,"_liver_coloc_input.csv")))

analyze <- function(x) {
  stopifnot(!anyDuplicated(x$snp), length(unique(x$center))==1L)
  if (sum(nzchar(x$snp),na.rm=TRUE)<100L || all(is.na(x$bx))) {
    return(data.frame(gene=gene,platform=x$platform[1],assay=x$assay[1],source="GTEx_V8_Liver_official_import_EMBL_EBI",
                      center=x$center[1],radius_bp=500000,n_snps=sum(is.finite(x$bx)),
                      pp_h0=NA,pp_h1=NA,pp_h2=NA,pp_h3=NA,pp_h4=NA,passes=NA,
                      top_shared_candidate=NA,candidate_rsid=NA,effect_allele=NA,candidate_pqtl_beta=NA,
                      candidate_eqtl_beta=NA,candidate_point_directions_agree=NA,eqtl_region_min_p=NA))
  }
  exposure <- list(snp=x$snp,beta=x$bx,varbeta=x$sx^2,MAF=x$maf_x,sdY=1,type="quant")
  liver <- list(snp=x$snp,beta=x$be,varbeta=x$se^2,MAF=x$maf_e,sdY=1,type="quant")
  co <- coloc::coloc.abf(exposure,liver,p1=1e-4,p2=1e-4,p12=1e-5)
  pp <- unname(co$summary)
  stopifnot(isTRUE(all.equal(sum(pp[-1]),1)))
  candidate <- co$results[which.max(co$results$SNP.PP.H4),]
  y <- x[match(candidate$snp,x$snp),]
  data.frame(gene=gene,platform=x$platform[1],assay=x$assay[1],source="GTEx_V8_Liver_official_import_EMBL_EBI",
             center=x$center[1],radius_bp=500000,n_snps=pp[1],
             pp_h0=pp[2],pp_h1=pp[3],pp_h2=pp[4],pp_h3=pp[5],pp_h4=pp[6],
             passes=pp[6]>.8,top_shared_candidate=y$snp, candidate_rsid=y$eqtl_rsid,
             effect_allele=y$ea,candidate_pqtl_beta=y$bx,candidate_eqtl_beta=y$be,
             candidate_point_directions_agree=sign(y$bx)==sign(y$be),
             eqtl_region_min_p=2*pnorm(max(abs(x$be/x$se)),lower.tail=FALSE))
}
result <- do.call(rbind,lapply(split(input,input$platform),analyze))
write.csv(result,file.path("outputs",paste0("c2_",stem,"_liver_coloc.csv")),row.names=FALSE)
print(result[,c("platform","n_snps","pp_h3","pp_h4","passes")])
