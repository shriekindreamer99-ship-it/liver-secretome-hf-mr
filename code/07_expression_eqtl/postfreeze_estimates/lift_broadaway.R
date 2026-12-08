suppressPackageStartupMessages(library(rtracklayer))
root <- 'work/postfreeze_estimates'
chain <- import.chain('work/b1/hg19ToHg38.over.chain')
back <- import.chain('private_inputs/liftover/hg38ToHg19.over.chain')
for (gene in c('APOH','MST1')) {
  from <- read.delim(file.path(root,paste0(gene,'_broadaway_grch37.tsv')),check.names=FALSE)
  valid <- c('A','C','G','T')
  from <- from[from$NEA %in% valid & from$EA %in% valid & from$NEA != from$EA, ]
  output <- from[integer(),]
  output$pos_hg38 <- integer()
  output$chain_strand <- character()
  if (nrow(from)) {
    original <- GRanges(paste0('chr',from$CHR),IRanges(from$POS,width=1L),strand='+')
    mapped <- liftOver(original,chain)
    indices <- which(lengths(mapped)==1L)
    hit <- unlist(mapped[indices],use.names=FALSE)
    reverse <- liftOver(hit,back)
    good <- vapply(seq_along(indices),function(i) {
      r <- reverse[[i]]
      length(r)==1L && as.character(seqnames(r))==as.character(seqnames(original[indices[i]])) &&
        start(r)==start(original[indices[i]]) && as.character(strand(r))=='+'
    },logical(1))
    good <- good & as.character(seqnames(hit))==as.character(seqnames(original[indices]))
    output <- from[indices[good],]
    output$pos_hg38 <- start(hit)[good]
    output$chain_strand <- as.character(strand(hit))[good]
  }
  write.table(output,file.path(root,paste0(gene,'_broadaway_grch38.tsv')),sep='\t',row.names=FALSE,quote=FALSE,na='')
  cat(gene,nrow(output),'unique coord mappings\n')
}
