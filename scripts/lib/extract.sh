#!/bin/bash
set -eu
cd "$(dirname "$0")/../.."
dir0=$(cd ../.. && pwd)
mkdir -p analysis/12_coloc/four/raw
cd analysis/12_coloc/four/raw
base=$dir0/data/gwas
for id in edu cog noncog G741 G858; do
 grp=ses; if [[ $id == G* ]]; then grp=flt; fi
 f=$base/$grp/common/$id/gwas/$id.gz
 grep -q 38 "$f.grch"
 tabix "$f" 1:71785502-72785502 5:87997027-89178865 6:97367036-98367036 11:95360642-96360642 > "$id.tsv"
done
smr=$dir0/software/linux/smr/smr-1.3.1-linux-x86_64/smr
blood=("$base"/eqtl/eqtlgen_v1/*.besd)
brain=$base/eqtl/BrainMeta_cis_eqtl_summary/BrainMeta_cis_eQTL_chr
getprobe(){
 "$smr" --beqtl-summary "$1" --probe "$2" --query 1 --out "$3" > "$3.log"
 test -s "$3.txt"
}
getprobe "${brain}1" ENSG00000172260.15 NEGR1
getprobe "${brain}5" ENSG00000164180.14 TMEM161B
