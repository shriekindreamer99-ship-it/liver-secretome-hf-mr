suppressPackageStartupMessages({
  library(Rsamtools)
  library(rtracklayer)
})
root <- Sys.getenv("REGIONAL_HERMES_ROOT", "work/c2")
data_file <- "private_inputs/hermes2/FORMAT-METAL_Pheno1_EUR.tsv.gz"
stopifnot(unname(tools::md5sum(data_file)) == "8f69640969a3990fbc812facb241d961")
to37 <- import.chain("private_inputs/liftover/hg38ToHg19.over.chain")
to38 <- import.chain("work/b1/hg19ToHg38.over.chain")
args <- commandArgs(trailingOnly=TRUE)
gene <- tolower(args[1])
chrom <- args[2]
label <- paste0("chr",chrom)
start38 <- as.integer(args[3])
end38 <- as.integer(args[4])
regions <- unlist(liftOver(GRanges(label, IRanges(start38,end38), strand="+"), to37))
regions <- regions[as.character(seqnames(regions))==label]
stopifnot(length(regions)>0L)
span <- c(max(1L,min(start(regions))-1000L),max(end(regions))+1000L)
stopifnot(abs(diff(span) - (end38-start38)) < 1000000L)
tb <- TabixFile(data_file)
filechr <- if (chrom %in% seqnamesTabix(tb)) chrom else label
rows <- scanTabix(tb, param = GRanges(filechr, IRanges(span[1],span[2])))[[1]]
con <- gzfile(data_file, "rt")
header <- readLines(con, n=1)
close(con)
dat <- read.delim(text=paste(c(header, rows), collapse="\n"), check.names=FALSE, quote="")
single <- nchar(dat$A1)==1L & nchar(dat$A2)==1L & dat$A1 %in% c("A","C","G","T") & dat$A2 %in% c("A","C","G","T")
dat <- dat[single, ,drop=FALSE]
mapped <- liftOver(GRanges(label, IRanges(dat$pos_b37, width=1L), strand="+"), to38)
idx <- which(lengths(mapped)==1L)
one <- unlist(mapped[idx])
unique_target <- which(as.character(seqnames(one))==label & start(one)>=start38 & start(one)<=end38)
picked <- dat[idx[unique_target], ,drop=FALSE]
picked$pos_hg38 <- start(one)[unique_target]
picked$chain_strand <- as.character(strand(one))[unique_target]
stopifnot(nrow(picked)>100L)
write.table(picked, file.path(root,paste0(gene,"_hermes.tsv")), sep="\t", quote=FALSE, row.names=FALSE, na="")
cat(gene,"HERMES regional GRCh38 SNVs",nrow(picked), "\n")
