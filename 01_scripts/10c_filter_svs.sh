#!/bin/bash
# 10c_filter_svs.sh
# Applies the phylogenetic filter and the whole-genome duplication flags decided in 10b,
# and splits the SVs of one reference into three VCFs.
# In : 09_filtered/REF/SVs_filtered.vcf.gz, 10_interspecific/REF/SVs_classified.tsv (from 10b)
# Out: 10_interspecific/REF/SVs_interspecific.vcf.gz  (kept)
#      10_interspecific/REF/SVs_phylo_removed.vcf.gz  (polymorphic in two clades)
#      10_interspecific/REF/SVs_wgd_flagged.vcf.gz    (homeolog block or too many 0/1 fish)
#      10_interspecific/REF/summary_10c.txt
# Usage: bash 01_scripts/10c_filter_svs.sh REF

HET_EXCESS=0.9

REF=$1
VCF=09_filtered/$REF/SVs_filtered.vcf.gz
OUT=10_interspecific/$REF
TABLE=$OUT/SVs_classified.tsv
set -euo pipefail

rm -f $OUT/ids_*.txt
awk -F'\t' -v H=$HET_EXCESS -v OUT=$OUT '
    NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    {
        id = $col["id"]
        if ($col["phylo_filter"] == "remove")                                print id > OUT "/ids_phylo_removed.txt"
        else if ($col["homeolog_block"] == "True" || $col["het_share"] >= H) print id > OUT "/ids_wgd_flagged.txt"
        else                                                                 print id > OUT "/ids_interspecific.txt"
    }' $TABLE

for SET in interspecific phylo_removed wgd_flagged; do
    touch $OUT/ids_$SET.txt
    bcftools view -i "ID=@$OUT/ids_$SET.txt" $VCF -Oz -o $OUT/SVs_$SET.vcf.gz
    bcftools index -t $OUT/SVs_$SET.vcf.gz
done

{
    echo "SVs in each set:"
    for SET in interspecific phylo_removed wgd_flagged; do
        echo "  $SET: $(wc -l < $OUT/ids_$SET.txt)"
    done
    echo
    echo "Removed by the phylogenetic filter, by type:"
    bcftools query -f '%INFO/SVTYPE\n' $OUT/SVs_phylo_removed.vcf.gz | sort | uniq -c
} > $OUT/summary_10c.txt
cat $OUT/summary_10c.txt
