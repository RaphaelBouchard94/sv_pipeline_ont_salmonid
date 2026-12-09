#!/bin/bash
# 05_align.sh
# Aligns each fish's reads to one reference (Winnowmap), sorts and indexes the BAM,
# and adds one line per fish to the summary table.
# In : 04_reads/FISH.fastq.gz, 03_reference/REF/genome.fa, 03_reference/REF/repetitive_k15.txt
# Out: 05_bam/REF/FISH.bam, FISH.bam.bai, FISH.stats.txt, 05_bam/REF/alignment_summary.tsv
# Usage: bash 01_scripts/05_align.sh REF [FISH]   (no FISH: every fish in 02_raw_data/samples_REF.txt)

THREADS=16
PRESET=map-ont
SORT_THREADS=4
SORT_MEMORY=2G

REF=$1
GENOME=03_reference/$REF/genome.fa
OUT=05_bam/$REF
SUMMARY=$OUT/alignment_summary.tsv
set -euo pipefail
mkdir -p $OUT 00_archive
FISH_LIST=${2:-$(cat 02_raw_data/samples_$REF.txt)}

if [ ! -f $SUMMARY ]; then
    echo -e "fish\treads\tmean_read_length\tpercent_mapped\tmean_depth\terror_rate\tmethylation_tags_in_1000_reads" > $SUMMARY
fi
GENOME_SIZE=$(awk '{s += $2} END {print s}' $GENOME.fai)

for FISH in $FISH_LIST; do
    LOG=00_archive/05_align_${REF}_$FISH.log
    winnowmap -W 03_reference/$REF/repetitive_k15.txt -ax $PRESET -y -t $THREADS \
        -R "@RG\tID:$FISH\tSM:$FISH" $GENOME 04_reads/$FISH.fastq.gz 2> $LOG \
        | samtools sort -@ $SORT_THREADS -m $SORT_MEMORY -o $OUT/$FISH.bam - 2>> $LOG
    samtools index $OUT/$FISH.bam
    samtools stats -@ $THREADS $OUT/$FISH.bam > $OUT/$FISH.stats.txt

    STATS=$OUT/$FISH.stats.txt
    READS=$(grep "^SN" $STATS | grep "raw total sequences:" | cut -f3)
    MAPPED=$(grep "^SN" $STATS | grep "reads mapped:" | cut -f3)
    LENGTH=$(grep "^SN" $STATS | grep "average length:" | cut -f3)
    BASES=$(grep "^SN" $STATS | grep "bases mapped (cigar):" | cut -f3)
    ERROR=$(grep "^SN" $STATS | grep "error rate:" | cut -f3)
    METHYL=$(samtools view $OUT/$FISH.bam | head -n 1000 | grep -c "MM:Z:" || true)

    awk -v f=$FISH -v r=$READS -v m=$MAPPED -v l=$LENGTH -v b=$BASES -v g=$GENOME_SIZE -v e=$ERROR -v t=$METHYL \
        'BEGIN {printf "%s\t%d\t%.0f\t%.1f\t%.1f\t%.4f\t%d\n", f, r, l, 100 * m / r, b / g, e, t}' >> $SUMMARY
    grep "^$FISH" $SUMMARY
done
