#!/bin/bash
# 10a_assembly_compare.sh
# Compares one reference genome with the one it is paired with in 02_raw_data/references.tsv
# (NUCmer, SyRI, plotsr), and lists the homeolog blocks of the first one.
# Chromosomes are first grouped (one-to-one, fission or fusion) and joined, so both genomes
# give SyRI the same chromosome names and number.
# In : 03_reference/REF/ and 03_reference/QRY/ (step 3a done for both)
# Out: 10_interspecific/REF/assembly/ (QRY_on_REF.paf, chromosome_groups.tsv, SyRI table and VCF,
#      plot, homeolog_blocks.bed)
# Usage: bash 01_scripts/10a_assembly_compare.sh REF
# Not run yet: MUMmer, SyRI and plotsr were not installed on the test machine.

MIN_IDENTITY=80
MIN_ALN_LEN=200
HOMEOLOG_MIN_LEN=5000
HOMEOLOG_MIN_ID=0.90
THREADS=64

REF=$1
QRY=$(awk -v r=$REF '$1 == r {print $3}' 02_raw_data/references.tsv)
NAME=${REF}_vs_$QRY
OUT=10_interspecific/$REF/assembly
LOG=00_archive/10a_$NAME.log
set -euo pipefail
mkdir -p $OUT 00_archive

for G in $REF $QRY; do
    if [ ! -s 03_reference/$G/chromosomes.fa ]; then
        samtools faidx 03_reference/$G/genome.fa $(cut -f1 03_reference/$G/keep_contigs.bed) \
            > 03_reference/$G/chromosomes.fa
        samtools faidx 03_reference/$G/chromosomes.fa
    fi
done
REF_FA=03_reference/$REF/chromosomes.fa
QRY_FA=03_reference/$QRY/chromosomes.fa

# 1. quick whole-genome alignment, used to group chromosomes here and to lift SVs over in 10d
minimap2 -cx asm20 -t $THREADS $REF_FA $QRY_FA > $OUT/${QRY}_on_$REF.paf 2>> $LOG

# 2. chromosome groups, then one joined chromosome per group in each genome (100 N between pieces, one line per chromosome)
python3 01_scripts/10a_pair_chromosomes.py $OUT/${QRY}_on_$REF.paf $REF_FA.fai $QRY_FA.fai \
    > $OUT/chromosome_groups.tsv
for SIDE in ref qry; do
    FA=$REF_FA
    if [ $SIDE = qry ]; then FA=$QRY_FA; fi
    rm -f $OUT/$SIDE.grouped.fa
    for GROUP in $(cut -f1 $OUT/chromosome_groups.tsv | uniq); do
        echo ">$GROUP" >> $OUT/$SIDE.grouped.fa
        awk -v g=$GROUP -v s=$SIDE '$1 == g && $2 == s {print $3, $4}' $OUT/chromosome_groups.tsv \
        | while read CHROM STRAND; do
            if [ $STRAND = "+" ]; then
                samtools faidx $FA $CHROM | grep -v ">" | tr -d '\n'
            else
                samtools faidx -i $FA $CHROM | grep -v ">" | tr -d '\n'
            fi
            printf 'N%.0s' $(seq 100)
        done >> $OUT/$SIDE.grouped.fa
        echo >> $OUT/$SIDE.grouped.fa
    done
done

# 3. NUCmer, SyRI, plotsr on the grouped chromosomes
nucmer --maxmatch -l 40 -b 500 -c 200 -t $THREADS -p $OUT/$NAME $OUT/ref.grouped.fa $OUT/qry.grouped.fa 2>> $LOG
delta-filter -m -i $MIN_IDENTITY -l $MIN_ALN_LEN $OUT/$NAME.delta > $OUT/$NAME.filt.delta
show-coords -THrd $OUT/$NAME.filt.delta > $OUT/$NAME.filt.coords

syri -c $OUT/$NAME.filt.coords -d $OUT/$NAME.filt.delta -r $OUT/ref.grouped.fa -q $OUT/qry.grouped.fa \
     --dir $OUT --prefix $NAME. 2>> $LOG

echo -e "#file\tname\n$OUT/ref.grouped.fa\t$REF\n$OUT/qry.grouped.fa\t$QRY" > $OUT/$NAME.genomes.txt
plotsr --sr $OUT/$NAME.syri.out --genomes $OUT/$NAME.genomes.txt -o $OUT/$NAME.plotsr.png 2>> $LOG

# 4. homeolog blocks: self-alignment, PAF columns 1,3,4 and 6,8,9 are the two copies, 10/11 is the identity
minimap2 -x asm20 -DP -t $THREADS $REF_FA $REF_FA 2>> $LOG \
    | awk -v L=$HOMEOLOG_MIN_LEN -v I=$HOMEOLOG_MIN_ID \
        '$11 >= L && $10 / $11 >= I {print $1 "\t" $3 "\t" $4; print $6 "\t" $8 "\t" $9}' \
    | sort -k1,1 -k2,2n | bedtools merge > $OUT/homeolog_blocks.bed

cut -f11 $OUT/$NAME.syri.out | sort | uniq -c
echo "$REF: chromosome groups: $(cut -f1 $OUT/chromosome_groups.tsv | uniq | wc -l)"
echo "$REF: homeolog blocks: $(wc -l < $OUT/homeolog_blocks.bed)"
