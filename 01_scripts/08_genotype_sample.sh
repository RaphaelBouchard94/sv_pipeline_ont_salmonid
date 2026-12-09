#!/bin/bash
# 08_genotype_sample.sh
# Genotypes every SV of step 7 again in each fish, from that fish's own reads.
# In : 07_population/REF/SVs_raw.vcf.gz, 05_bam/REF/FISH.bam
# Out: 08_genotyped/REF/FISH.vcf.gz
# Usage: bash 01_scripts/08_genotype_sample.sh REF [FISH]   (no FISH: every fish in 02_raw_data/samples_REF.txt)

THREADS=8

REF=$1
OUT=08_genotyped/$REF
set -euo pipefail
mkdir -p $OUT 00_archive
FISH_LIST=${2:-$(cat 02_raw_data/samples_$REF.txt)}

for FISH in $FISH_LIST; do
    LOG=00_archive/08_genotype_${REF}_$FISH.log
    bcftools view -s $FISH 07_population/$REF/SVs_raw.vcf.gz -Ov -o $OUT/$FISH.input.vcf
    sniffles --input 05_bam/$REF/$FISH.bam --genotype-vcf $OUT/$FISH.input.vcf \
        --vcf $OUT/$FISH.genotyped.vcf --reference 03_reference/$REF/genome.fa --threads $THREADS \
        > $LOG 2>&1

    # Sniffles 2.8.1 writes 5 values per genotype but announces 4 in FORMAT
    sed -e 's/\tGT:GQ:DR:DV\t/\tGT:GQ:DR:DV:ID\t/' \
        -e 's/^\(##FORMAT=<ID=DV,.*\)$/\1\n##FORMAT=<ID=ID,Number=1,Type=String,Description="Sniffles ID">/' \
        $OUT/$FISH.genotyped.vcf | bcftools sort -Oz -o $OUT/$FISH.vcf.gz 2>> $LOG
    bcftools index -t $OUT/$FISH.vcf.gz
    rm $OUT/$FISH.input.vcf $OUT/$FISH.genotyped.vcf
    echo "$FISH: genotyped"
done
