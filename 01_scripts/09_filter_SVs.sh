#!/bin/bash
# 09_filter_SVs.sh
# Combines the SVs of step 7 with the genotypes of step 8, applies seven filters and writes a summary.
# In : 07_population/REF/SVs_raw.vcf.gz, 08_genotyped/REF/FISH.vcf.gz, 03_reference/REF/keep_contigs.bed
# Out: 09_filtered/REF/SVs_all.vcf.gz, SVs_filtered.vcf.gz, summary.txt
# Usage: bash 01_scripts/09_filter_SVs.sh REF

MIN_SVLEN=50
MIN_READS=4      # 3 for the low-depth kokanee test
MAX_MISSING=1    # 1 = off: step 10b checks missing genotypes per group. 0.5 for a within-species run

REF=$1
OUT=09_filtered/$REF
TMP=$OUT/tmp
set -euo pipefail
mkdir -p $TMP

count () {
    bcftools view -H $1 | wc -l
}

bcftools view -G 07_population/$REF/SVs_raw.vcf.gz -Oz -o $TMP/sites.vcf.gz
bcftools index -t $TMP/sites.vcf.gz
GENOTYPES=$(for FISH in $(cat 02_raw_data/samples_$REF.txt); do echo 08_genotyped/$REF/$FISH.vcf.gz; done)
bcftools merge -m none $TMP/sites.vcf.gz $GENOTYPES -Ou \
    | bcftools +fill-tags -Oz -o $OUT/SVs_all.vcf.gz -- -t AC,AN,AF,NS
bcftools index -t $OUT/SVs_all.vcf.gz

bcftools view -T 03_reference/$REF/keep_contigs.bed $OUT/SVs_all.vcf.gz -Oz -o $TMP/1.vcf.gz
bcftools view -f PASS                               $TMP/1.vcf.gz      -Oz -o $TMP/2.vcf.gz
bcftools view -e 'INFO/SVTYPE="BND"'                $TMP/2.vcf.gz      -Oz -o $TMP/3.vcf.gz
bcftools view -i "abs(INFO/SVLEN) >= $MIN_SVLEN"    $TMP/3.vcf.gz      -Oz -o $TMP/4.vcf.gz
bcftools view -c 1                                  $TMP/4.vcf.gz      -Oz -o $TMP/5.vcf.gz
bcftools view -i "N_PASS(GT=\"alt\" & FMT/DV >= $MIN_READS) >= 0.5 * N_PASS(GT=\"alt\")" \
                                                    $TMP/5.vcf.gz      -Oz -o $TMP/6.vcf.gz
bcftools view -i "F_MISSING <= $MAX_MISSING"        $TMP/6.vcf.gz      -Oz -o $OUT/SVs_filtered.vcf.gz
bcftools index -t $OUT/SVs_filtered.vcf.gz

{
    echo "SVs left after each filter"
    echo -e "all\t$(count $OUT/SVs_all.vcf.gz)"
    echo -e "1 chromosomes\t$(count $TMP/1.vcf.gz)"
    echo -e "2 PASS\t$(count $TMP/2.vcf.gz)"
    echo -e "3 no BND\t$(count $TMP/3.vcf.gz)"
    echo -e "4 >= $MIN_SVLEN bp\t$(count $TMP/4.vcf.gz)"
    echo -e "5 >= 1 carrier\t$(count $TMP/5.vcf.gz)"
    echo -e "6 >= $MIN_READS reads\t$(count $TMP/6.vcf.gz)"
    echo -e "7 missing <= $MAX_MISSING\t$(count $OUT/SVs_filtered.vcf.gz)"
    echo
    echo "Kept SVs by type"
    bcftools query -f '%INFO/SVTYPE\n' $OUT/SVs_filtered.vcf.gz | sort | uniq -c
    echo
    echo -e "Singletons (one carrier)\t$(count <(bcftools view -i 'N_PASS(GT="alt") == 1' $OUT/SVs_filtered.vcf.gz))"
    echo -e "1/1 in every fish\t$(count <(bcftools view -i 'N_PASS(GT="AA") == N_SAMPLES' $OUT/SVs_filtered.vcf.gz))"
    echo
    echo "Genotypes per fish"
    echo -e "fish\t0/0\t0/1\t1/1\t./."
    bcftools query -f '[%SAMPLE\t%GT\n]' $OUT/SVs_filtered.vcf.gz \
        | awk '{n[$1 " " $2]++; fish[$1] = 1}
               END {for (f in fish) print f "\t" n[f " 0/0"]+0 "\t" n[f " 0/1"]+0 "\t" n[f " 1/1"]+0 "\t" n[f " ./."]+0}' \
        | sort
} > $OUT/summary.txt

rm -r $TMP
cat $OUT/summary.txt
