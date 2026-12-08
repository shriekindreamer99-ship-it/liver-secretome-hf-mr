suppressPackageStartupMessages({library(Rsamtools); library(rtracklayer)})
root <- 'work/final_two'
inputs <- read.csv(file.path(root,'coverage_requests.csv'), colClasses='character')
targets <- unique(inputs[,c('chr38','pos38')])
back <- import.chain('private_inputs/liftover/hg38ToHg19.over.chain')
forward <- import.chain('work/b1/hg19ToHg38.over.chain')
pos <- GRanges(paste0('chr',targets$chr38),IRanges(as.integer(targets$pos38),width=1L),strand='+')
loc37 <- liftOver(pos,back)
targets$chr37 <- targets$pos37 <- targets$strand <- ''
targets$status <- 'no_or_multiple_mappings'
idx <- which(lengths(loc37)==1L)
hf <- unlist(loc37[idx],use.names=FALSE)
return38 <- liftOver(hf,forward)
keep <- vapply(seq_along(idx),function(j) {
  x <- return38[[j]]; i <- idx[j]
  length(x)==1L && as.character(seqnames(x))==as.character(seqnames(pos[i])) && start(x)==start(pos[i]) && as.character(strand(x))=='+'
},logical(1))
ok <- idx[keep]; mapped <- hf[keep]
targets$chr37[ok] <- sub('^chr','',as.character(seqnames(mapped)))
targets$pos37[ok] <- as.character(start(mapped))
targets$strand[ok] <- as.character(strand(mapped))
targets$status[ok] <- 'unique_roundtrip'
write.csv(targets,file.path(root,'coverage_mapping.csv'),row.names=FALSE)

hermes <- 'private_inputs/hermes2/FORMAT-METAL_Pheno1_EUR.tsv.gz'
stopifnot(unname(tools::md5sum(hermes))=='8f69640969a3990fbc812facb241d961')
tb <- TabixFile(hermes)
small <- subset(targets,status=='unique_roundtrip' & chr38!='17')
safe_chr <- ifelse(small$chr37 %in% seqnamesTabix(tb),small$chr37,paste0('chr',small$chr37))
stopifnot(all(safe_chr %in% seqnamesTabix(tb)))
raw <- unique(unlist(scanTabix(tb,param=GRanges(safe_chr,IRanges(as.integer(small$pos37),width=1L))),use.names=FALSE))
con <- gzfile(hermes,'rt'); header <- readLines(con,1L); close(con)
writeLines(c(header,raw),file.path(root,'hermes_target_sites.tsv'))
cat(nrow(targets),'unique GRCh38 positions;',length(ok),'round trips;',length(raw),'HERMES2 rows outside archived APOH region\n')
