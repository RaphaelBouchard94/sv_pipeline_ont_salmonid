#!/bin/bash
# 06_sniffles_sample.sh
# Finds the SV candidates of each fish (first half of Sniffles2 population calling).
# In : 05_bam/REF/FISH.bam, 03_reference/REF/genome.fa
# Out: 06_sniffles/REF/FISH.snf (for step 7), 06_sniffles/REF/FISH.vcf.gz (this fish alone, for checking)
# Usage: bash 01_scripts/06_sniffles_sample.sh REF [FISH]   (no FISH: every fish in 02_raw_data/samples_REF.txt)

THREADS=8

REF=$1
OUT=06_sniffles/$REF
set -euo pipefail
mkdir -p $OUT 00_archive
FISH_LIST=${2:-$(cat 02_raw_data/samples_$REF.txt)}

for FISH in $FISH_LIST; do
    sniffles --input 05_bam/$REF/$FISH.bam --reference 03_reference/$REF/genome.fa --threads $THREADS \
        --snf $OUT/$FISH.snf --vcf $OUT/$FISH.vcf.gz \
        > 00_archive/06_sniffles_${REF}_$FISH.log 2>&1
    echo "$FISH: $(bcftools view -H $OUT/$FISH.vcf.gz | wc -l) SVs on its own"
done
