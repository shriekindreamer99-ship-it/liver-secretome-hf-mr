suppressPackageStartupMessages({
  library(data.table)
  library(rtracklayer)
})
root <- "work/b1"
x <- fread(file.path(root,"haas_hg19.tsv"), colClasses = c(chr="character"))
x[, pos_hg19 := pos]
x[, chr_hg19 := sub("^chr","",chr)]
ch <- import.chain(file.path(root,"hg19ToHg38.over.chain"))
ranges <- GRanges(paste0("chr",x$chr_hg19),IRanges(x$pos,x$pos),strand="+")
lift <- liftOver(ranges,ch)
mapped <- lengths(lift)==1L
zz <- unlist(lift[mapped])
jj <- x[mapped]
jj[, chr := sub("^chr","",as.character(seqnames(zz)))]
jj[, pos := start(zz)]
jj[, keep := chr == chr_hg19 & width(zz)==1L & pos>0]
jj <- jj[keep==TRUE][, keep := NULL]
reverse <- as.character(strand(zz))[x[mapped]$chr_hg19 == sub("^chr","",as.character(seqnames(zz))) & width(zz)==1L & start(zz)>0]=="-"
jj[reverse, ea := chartr("ACGT","TGCA",ea)]
jj[reverse, oa := chartr("ACGT","TGCA",oa)]
jj[, liftover_strand := ifelse(reverse,"-","+")]
failed <- x[!mapped]
extra <- x[mapped][x[mapped]$chr_hg19 != sub("^chr","",as.character(seqnames(zz))) | width(zz)!=1L | start(zz)<=0]
fwrite(jj,file.path(root,"haas_hg38.tsv"),sep="\t")
fwrite(rbind(failed,extra),file.path(root,"haas_liftover_failure.tsv"),sep="\t")
cat(nrow(x),"Haas SNVs above threshold;", nrow(jj),"lifted to matching chromosome.\n")
