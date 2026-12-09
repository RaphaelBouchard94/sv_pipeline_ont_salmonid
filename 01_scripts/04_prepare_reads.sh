#!/bin/bash
# 04_prepare_reads.sh
# Converts each fish's reads to FASTQ, keeps reads >= 1 kb and >= Q10, keeps the methylation tags.
# Runs once per fish, whatever the reference.
# In : 02_raw_data/FISH.bam (unaligned, from dorado) or 02_raw_data/FISH.fastq.gz
# Out: 04_reads/FISH.fastq.gz
# Usage: bash 01_scripts/04_prepare_reads.sh [FISH]   (no FISH: every fish in 02_raw_data/fish_table.tsv)

MIN_LENGTH=1000
MIN_QUALITY=10     # 7 for R9.4.1 reads
THREADS=8

set -euo pipefail
mkdir -p 04_reads 00_archive
FISH_LIST=${1:-$(cut -f1 02_raw_data/fish_table.tsv)}

for FISH in $FISH_LIST; do
    LOG=00_archive/04_prepare_reads_$FISH.log
    if [ -f 02_raw_data/$FISH.bam ]; then
        samtools fastq -T MM,ML,MN 02_raw_data/$FISH.bam 2> $LOG \
            | chopper --minlength $MIN_LENGTH --quality $MIN_QUALITY --threads $THREADS 2>> $LOG \
            | bgzip -@ $THREADS > 04_reads/$FISH.fastq.gz
    else
        samtools import -u -T MM,ML,MN -0 02_raw_data/$FISH.fastq.gz 2> $LOG \
            | samtools fastq -T MM,ML,MN - 2>> $LOG \
            | chopper --minlength $MIN_LENGTH --quality $MIN_QUALITY --threads $THREADS 2>> $LOG \
            | bgzip -@ $THREADS > 04_reads/$FISH.fastq.gz
    fi
    echo "$FISH: $(grep -i kept $LOG)"
done
