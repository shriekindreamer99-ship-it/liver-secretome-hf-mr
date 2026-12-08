#!/bin/zsh
set -eu
set -o pipefail
target=work/b1/nafld_hg38.tsv
gzip -dc work/b1/inputs/finngen_R13_NAFLD.gz | LC_ALL=C awk -F '\t' '
BEGIN {OFS="\t"; print "exposure","chr","pos","rsid","ea","oa","beta","se","logp","eaf"}
NR==1 {
  if ($1!="#chrom" || $7!="pval" || $10!="sebeta" || $11!="af_alt"){print "unexpected FinnGen R13 header" > "/dev/stderr"; exit 2}
  next
}
$7!="" && $7+0<5e-8 && $8+0>7.30102999566398 && $3 ~ /^[ACGT]$/ && $4 ~ /^[ACGT]$/ && $10+0>0 && ($9/$10)^2>10 {
  print "NAFLD", $1,$2,$5,$4,$3,$9,$10,$8,$11
}' > "$target.tmp"
mv "$target.tmp" "$target"
wc -l "$target"
