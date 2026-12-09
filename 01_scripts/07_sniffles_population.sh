#!/bin/bash
# 07_sniffles_population.sh
# Calls the SVs of all fish on one reference together: one line per SV, one genotype per fish.
# In : 06_sniffles/REF/FISH.snf for every fish in 02_raw_data/samples_REF.txt
# Out: 07_population/REF/SVs_raw.vcf.gz
# Usage: bash 01_scripts/07_sniffles_population.sh REF

THREADS=32

REF=$1
OUT=07_population/$REF
set -euo pipefail
mkdir -p $OUT 00_archive

rm -f $OUT/snf_list.tsv
for FISH in $(cat 02_raw_data/samples_$REF.txt); do
    echo -e "06_sniffles/$REF/$FISH.snf\t$FISH" >> $OUT/snf_list.tsv
done

sniffles --input $OUT/snf_list.tsv --vcf $OUT/SVs_raw.vcf.gz \
    --reference 03_reference/$REF/genome.fa --threads $THREADS > 00_archive/07_sniffles_population_$REF.log 2>&1

echo "$REF: SVs found: $(bcftools view -H $OUT/SVs_raw.vcf.gz | wc -l)"
