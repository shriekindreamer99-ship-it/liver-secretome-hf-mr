suppressPackageStartupMessages({
library(data.table)
library(Rsamtools)
library(GenomicRanges)
})
base <- "work/b1"
options(timeout=80)
h <- fread(file.path(base,"haas_leads.tsv"),select=c("chr","pos"))
f <- fread(file.path(base,"nafld_leads.tsv"),select=c("chr","pos"))
both <- unique(rbind(h,f))
url <- paste0("http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90797001-GCST90798000/",
"GCST90797578/harmonised/GCST90797578.h.tsv.gz")
path <- TabixFile(file=url,index=file.path(base,"inputs","GCST90797578.h.tsv.gz.tbi"))
head <- headerTabix(path)
print(head$seqnames)
selected <- scanTabix(path,param=GRanges(as.character(both$chr),IRanges(both$pos,both$pos)))
stopifnot(length(selected)==nrow(both))
out <- file.path(base,"lvm_hits_r_haas_nafld.tsv")
header <- strsplit(readLines(gzfile(file.path(base,"lv_ranges","0-65536.bgzf")),n=1L),"\r",fixed=FALSE)[[1]][1]
writeLines(c(header,unique(unlist(selected))),out)
cat("Retrieved",sum(lengths(selected)),"official records.\n")
