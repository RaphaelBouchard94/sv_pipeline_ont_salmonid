#!/bin/bash
# 03a_prepare_reference.sh
# Downloads one reference genome, indexes it and lists the chromosomes to keep.
# In : 02_raw_data/references.tsv (reference, NCBI accession or FASTA file, compared with)
# Out: 03_reference/REF/genome.fa, genome.fa.fai, keep_contigs.bed
# Usage: bash 01_scripts/03a_prepare_reference.sh REF

KEEP_PATTERN="^NC_"
MIN_LENGTH=1000000

REF=$1
DIR=03_reference/$REF
LOG=00_archive/03a_prepare_reference_$REF.log
set -euo pipefail
mkdir -p $DIR 00_archive
ACCESSION=$(awk -v r=$REF '$1 == r {print $2}' 02_raw_data/references.tsv)

if [ -f "$ACCESSION" ]; then
    cp $ACCESSION $DIR/genome.fa
else
    datasets download genome accession $ACCESSION --include genome --filename $DIR/genome.zip 2>> $LOG
    unzip -p $DIR/genome.zip "ncbi_dataset/data/*/*.fna" > $DIR/genome.fa
    rm $DIR/genome.zip
fi

samtools faidx $DIR/genome.fa
awk -v p="$KEEP_PATTERN" -v m=$MIN_LENGTH '$1 ~ p && $2 >= m {print $1 "\t0\t" $2}' \
    $DIR/genome.fa.fai > $DIR/keep_contigs.bed

N=$(wc -l < $DIR/keep_contigs.bed)
echo "$REF: chromosomes kept: $N"
if [ $N -eq 0 ]; then
    echo "No sequence name matches $KEEP_PATTERN: set another KEEP_PATTERN"
    exit 1
fi
