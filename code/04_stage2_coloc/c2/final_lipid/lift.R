suppressPackageStartupMessages(library(rtracklayer))
root <- 'work/c2/final_lipid'
to38 <- import.chain('work/b1/hg19ToHg38.over.chain')
for (field in c('30640', '30780', '30870')) {
  folder <- file.path(root, field)
  raw <- read.delim(file.path(folder, 'region_grch37.tsv'), check.names=FALSE)
  raw <- raw[raw$chr==17 & raw$ref %in% c('A','C','G','T') & raw$alt %in% c('A','C','G','T') & raw$ref!=raw$alt, ]
  mapped <- liftOver(GRanges('chr17', IRanges(raw$pos,width=1L), strand='+'), to38)
  valid <- which(lengths(mapped)==1L)
  unique_hits <- unlist(mapped[valid], use.names=FALSE)
  keep <- as.character(seqnames(unique_hits))=='chr17' & start(unique_hits)>=65714462L & start(unique_hits)<=66714462L
  result <- raw[valid[keep], c('pos','ref','alt','af_EUR','beta_EUR','se_EUR','low_confidence_EUR')]
  result$pos_hg38 <- start(unique_hits)[keep]
  result$chain_strand <- as.character(strand(unique_hits))[keep]
  stopifnot(nrow(result)>5000L, any(result$pos_hg38==66214462L))
  write.table(result, file.path(folder,'region_grch38.tsv'), quote=FALSE, sep='\t', row.names=FALSE, na='NA')
}
