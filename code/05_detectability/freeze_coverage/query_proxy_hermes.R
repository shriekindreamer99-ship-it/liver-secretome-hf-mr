suppressPackageStartupMessages({
  library(Rsamtools)
  library(rtracklayer)
})
root <- 'work/freeze_coverage'
source_file <- 'private_inputs/hermes2/FORMAT-METAL_Pheno1_EUR.tsv.gz'
stopifnot(unname(tools::md5sum(source_file))=='8f69640969a3990fbc812facb241d961')
requests <- read.csv(file.path(root,'proxy_outcome_requests.csv'),colClasses=c(chrom='character'))
sites <- unique(requests[requests$outcome=='hermes',c('chrom','pos_grch38')])
to37 <- import.chain('private_inputs/liftover/hg38ToHg19.over.chain')
to38 <- import.chain('work/b1/hg19ToHg38.over.chain')
targets <- GRanges(paste0('chr',sites$chrom),IRanges(sites$pos_grch38,width=1L),strand='+')
mapping <- liftOver(targets,to37)
keep <- which(lengths(mapping)==1L)
lifted <- unlist(mapping[keep],use.names=FALSE)
reverse <- liftOver(lifted,to38)
valid <- vapply(seq_along(keep),function(i) {
  r <- reverse[[i]]
  length(r)==1L && as.character(seqnames(r))==as.character(seqnames(targets[keep[i]])) &&
    start(r)==start(targets[keep[i]]) && as.character(strand(r))=='+'
},logical(1))
valid_native <- as.character(seqnames(lifted))==paste0('chr',sites$chrom[keep])
keep <- keep[valid & valid_native]
lifted <- lifted[valid & valid_native]
ledger <- sites
ledger$native_chrom <- NA_character_
ledger$native_pos <- NA_integer_
ledger$chain_strand <- NA_character_
ledger$mapping_status <- 'lift_unresolved'
ledger$native_chrom[keep] <- sub('^chr','',as.character(seqnames(lifted)))
ledger$native_pos[keep] <- start(lifted)
ledger$chain_strand[keep] <- as.character(strand(lifted))
ledger$mapping_status[keep] <- 'mapped'
tabix <- TabixFile(source_file)
actual_chr <- seqnamesTabix(tabix)
resolved_chr <- vapply(ledger$native_chrom[keep],function(s) {
  if (s %in% actual_chr) s else if (paste0('chr',s) %in% actual_chr) paste0('chr',s) else if(s=='X' && '23' %in% actual_chr) '23' else NA_character_
},character(1))
ledger$mapping_status[keep[is.na(resolved_chr)]] <- 'chromosome_absent_in_summary'
query <- GRanges(resolved_chr[!is.na(resolved_chr)],IRanges(ledger$native_pos[keep][!is.na(resolved_chr)],width=1L))
con <- gzfile(source_file,'rt'); header <- readLines(con,n=1); close(con)
lines <- if (length(query)) unique(unlist(scanTabix(tabix,param=query),use.names=FALSE)) else character()
writeLines(c(header,lines),file.path(root,'proxy_hermes_hits.tsv'))
write.table(ledger,file.path(root,'proxy_hermes_coordinates.tsv'),sep='\t',row.names=FALSE,quote=FALSE,na='')
cat('HERMES2,',nrow(ledger),'requested native mappings,',length(lines),'raw rows\n')
