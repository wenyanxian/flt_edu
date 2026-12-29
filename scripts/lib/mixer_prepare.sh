#!/usr/bin/env bash
# One trait per call. Use GNU sort to avoid storing ~10M rsIDs in a Python set.
set -euo pipefail
export LC_ALL=C
src=$1
out=$2
qc=$3
fallback=$4
limit=$5
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
gzip -dc -- "$src" |
awk -v fill="$fallback" -v limit="$limit" -v stat="$work/qc" '
BEGIN { FS=OFS="\t"; num="^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$" }
NR==1 {
  if ($1!="SNP" || $2!="CHR" || $4!="EA" || $5!="NEA" || $7!="N" || $8!="BETA" || $9!="SE") {
     print "Unexpected GWAS header: " $0 > "/dev/stderr"; exit 2
  }
  next
}
limit && NR>limit+1 { next }
{
  n++
  if ($1 !~ /^rs[0-9]+$/ || $2 !~ /^([1-9]|1[0-9]|2[0-2])$/) { bad_id++; next }
  a=toupper($4); b=toupper($5)
  if (a !~ /^[ACGT]$/ || b !~ /^[ACGT]$/ || a==b) { bad_snv++; next }
  if ((a b) ~ /^(AT|TA|CG|GC)$/) { pal++; next }
  if ($8 !~ num || $9 !~ num || $9+0<=0) { bad_z++; next }
  z=sprintf("%.12g",($8+0)/($9+0))
  if (z !~ num) { bad_z++; next }
  nn=$7
  if (fill>0 && (nn=="NA" || nn=="" || nn==".")) { nn=fill; filled++ }
  if (nn !~ num || nn+0<=0) { bad_n++; next }
  print $1,a,b,nn,z
}
END {
  print n+0,bad_id+0,bad_snv+0,pal+0,bad_z+0,bad_n+0,filled+0 > stat
}' |
sort --parallel=2 -S 512M -T "$work" -k1,1 |
awk -v stat="$work/count" '
BEGIN { FS=OFS="\t"; print "SNP","A1","A2","N","Z" }
function flush_row() {
  if (cnt>1) { dup+=cnt; return }
  if (!cnt) return
  print row
  if (!n || nn<lo) lo=nn
  if (!n || nn>hi) hi=nn
  n++
}
prev!=$1 { flush_row(); prev=$1; row=$0; nn=$4+0; cnt=0 }
{cnt++}
END { flush_row(); if (!n) exit 3; print dup+0,n,lo,hi > stat }
' | gzip -n -1 > "$out"
printf 'read\tbad_id_or_chr\tbad_snv\tpalindromic\tbad_z\tbad_n\tfilled_n_before_dedup\tduplicate_rows\tkept\tn_min\tn_max\n' > "$qc"
paste "$work/qc" "$work/count" >> "$qc"
