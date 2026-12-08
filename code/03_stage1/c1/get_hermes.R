suppressPackageStartupMessages({
  library(Rsamtools)
  library(rtracklayer)
})

root <- "work/c1"
release <- "private_inputs/hermes2"
data_file <- file.path(release, "FORMAT-METAL_Pheno1_EUR.tsv.gz")
md5 <- strsplit(readLines(paste0(data_file, ".md5"), n = 1), "[[:space:]]+")[[1]][1]
stopifnot(md5 == "8f69640969a3990fbc812facb241d961", unname(tools::md5sum(data_file)) == md5)
leads <- read.csv("outputs/c1_stage1_leads.csv", colClasses = "character")
stopifnot(nrow(leads) == 117L, !anyDuplicated(leads$gene))

chain_path <- "private_inputs/liftover/hg38ToHg19.over.chain"
chain <- import.chain(chain_path)
gr <- GRanges(paste0("chr", leads$chr_hg38), IRanges(as.integer(leads$pos_hg38), width = 1L), strand = "+")
mapped <- liftOver(gr, chain)
target <- data.frame(gene = leads$gene, status = "unmapped", chr_b37 = NA_character_,
                     pos_b37 = NA_integer_, chain_strand = NA_character_)
target$status[lengths(mapped) > 1L] <- "multi_mapping"
for (i in which(lengths(mapped) == 1L)) {
  hit <- mapped[[i]]
  stopifnot(width(hit) == 1L, as.character(strand(hit)) %in% c("+", "-"))
  target$status[i] <- "unique"
  target$chr_b37[i] <- sub("^chr", "", as.character(seqnames(hit)))
  target$pos_b37[i] <- start(hit)
  target$chain_strand[i] <- as.character(strand(hit))
}
tb <- TabixFile(data_file)
contigs <- seqnamesTabix(tb)
idx <- which(target$status == "unique")
candidate <- target$chr_b37[idx]
needs_prefix <- !candidate %in% contigs & paste0("chr", candidate) %in% contigs
candidate[needs_prefix] <- paste0("chr", candidate[needs_prefix])
idx <- idx[candidate %in% contigs]
params <- GRanges(candidate[candidate %in% contigs], IRanges(target$pos_b37[idx], width = 1L))
con <- gzfile(data_file, open = "rt")
header <- readLines(con, n = 1L)
close(con)
hits <- unique(unlist(scanTabix(tb, param = params), use.names = FALSE))
stopifnot(startsWith(header, "#key"), length(hits) > 20L)
writeLines(c(header, hits), file.path(root, "hermes_hits.tsv"))
write.table(target, file.path(root, "hermes_mapping.tsv"), sep = "\t", row.names = FALSE, quote = FALSE, na = "")
cat("HERMES2 Pheno1 MD5", md5, "with", length(hits), "target rows. Mapping counts\n")
print(table(target$status))
