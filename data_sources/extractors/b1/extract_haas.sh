#!/bin/zsh
set -eu
set -o pipefail
target=work/b1/haas_hg19.tsv
gzip -dc 'private_inputs/downloads/ebi-a-GCST90029073.vcf.gz' | LC_ALL=C awk -F '\t' '
BEGIN {OFS="\t"; print "exposure","chr","pos","rsid","ea","oa","beta","se","logp","eaf"}
/^#/ {next}
length($4)==1 && length($5)==1 && $4 ~ /^[ACGT]$/ && $5 ~ /^[ACGT]$/ {
  split($9,field,":"); split($10,value,":")
  for (i in field) info[field[i]]=value[i]
  if (info["LP"]!="." && info["LP"]>7.30102999566398 && info["SE"]+0>0 && (info["ES"]/info["SE"])^2>10) {
    print "Haas", $1, $2, $3, $5, $4, info["ES"], info["SE"], info["LP"], info["AF"]
  }
  for (i in info) delete info[i]
}' > "$target.tmp"
mv "$target.tmp" "$target"
wc -l "$target"
