suppressPackageStartupMessages(library(coloc))
root <- 'work/c2/final_lipid'
dat <- read.csv(file.path(root,'coloc_input.csv'))
center <- '17:66214462:A:C'
parts <- split(dat, list(dat$lipid,dat$comparator), drop=TRUE)
stopifnot(length(parts)==9L)
run <- function(d) {
  stopifnot(nrow(d)>100L, !anyDuplicated(d$snp), sum(d$snp==center)==1L)
  d1 <- list(snp=d$snp,beta=d$bx,varbeta=d$sx^2,MAF=d$maf_x)
  if (d$comparator[1]=='HERMES2_HF') {
    d1$type <- 'cc'
    d1$s <- 139533/1708342
  } else {
    d1$type <- 'quant'
    d1$sdY <- 1
  }
  d2 <- list(snp=d$snp,beta=d$by,varbeta=d$sy^2,MAF=d$maf_y,type='quant',sdY=1)
  co <- coloc.abf(d1,d2,p1=1e-4,p2=1e-4,p12=1e-5)
  pp <- unname(co$summary[-1L])
  stopifnot(abs(sum(pp)-1)<1e-10, co$summary[1]==nrow(d))
  variants <- co$results
  lead <- variants[which.max(variants$SNP.PP.H4), ]
  i <- match(center,variants$snp)
  wald_p <- function(z) 2*pnorm(-abs(z))
  data.frame(lipid=d$lipid[1], pan_ukb_field=d$field[1], comparator=d$comparator[1],
             region_GRCh38='chr17:65714462-66714462', n_lipid_EUR=d$n_y[1], n_shared_SNP=nrow(d),
             n_lipid_eligible_SNP=d$n_lipid_EUR_available[1], n_comparator_eligible_SNP=d$n_target_available[1],
             PP.H0=pp[1],PP.H1=pp[2],PP.H2=pp[3],PP.H3=pp[4],PP.H4=pp[5],passes=pp[5]>.8,
             top_shared_candidate=lead$snp, top_SNP.PP.H4=lead$SNP.PP.H4,
             rs1801689_in_overlap=TRUE, rs1801689_SNP.PP.H4=variants$SNP.PP.H4[i],
             rs1801689_lipid_p=wald_p(d$by[d$snp==center]/d$sy[d$snp==center]),
             region_comparator_min_p=min(wald_p(d$bx/d$sx)), region_lipid_min_p=min(wald_p(d$by/d$sy)),
             lipid_lead_on_overlap=d$snp[which.max(abs(d$by/d$sy))],
             p1_effective=co$priors['p1'],p2_effective=co$priors['p2'],p12_effective=co$priors['p12'],
             coloc_version=as.character(packageVersion('coloc')))
}
result <- do.call(rbind,lapply(parts,run))
result <- result[order(match(result$lipid,c('ApoB','LDL-C','TG')),match(result$comparator,c('APOH_deCODE','APOH_UKB_PPP','HERMES2_HF'))),]
write.csv(result,'outputs/apoh_hf_lipid_coloc.csv',row.names=FALSE)
print(result[,c('lipid','comparator','n_shared_SNP','PP.H1','PP.H2','PP.H3','PP.H4','top_shared_candidate','rs1801689_lipid_p')],row.names=FALSE)
