#!/bin/bash
# 03b_repetitive_kmers.sh
# Lists the 0.02% most frequent 15-mers of one genome for Winnowmap.
# In : 03_reference/REF/genome.fa
# Out: 03_reference/REF/repetitive_k15.txt
# Usage: bash 01_scripts/03b_repetitive_kmers.sh REF

THREADS=32
MEMORY_GB=64

REF=$1
DIR=03_reference/$REF
LOG=00_archive/03b_meryl_$REF.log
set -euo pipefail
mkdir -p 00_archive

meryl count k=15 threads=$THREADS memory=$MEMORY_GB output $DIR/merylDB $DIR/genome.fa 2>> $LOG
meryl print greater-than distinct=0.9998 $DIR/merylDB > $DIR/repetitive_k15.txt 2>> $LOG
rm -r $DIR/merylDB

echo "$REF: repetitive k-mers: $(wc -l < $DIR/repetitive_k15.txt)"
