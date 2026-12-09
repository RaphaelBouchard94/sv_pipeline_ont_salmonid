#!/bin/bash
# run_all.sh
# Runs the whole pipeline from the top folder.
# Usage: bash 01_scripts/run_all.sh within    steps 2 to 9 for every reference (within species)
#        bash 01_scripts/run_all.sh between   step 10 for every reference, once "within" is done

PARALLEL=4     # 4 fish x 16 threads = 64 cores, 4 x ~60 GB fits in 252 GB

STAGE=$1
REFERENCES=$(cut -f1 02_raw_data/references.tsv)
set -euo pipefail

per_fish () {
    cat 02_raw_data/samples_$2.txt | xargs -P $PARALLEL -I {} bash 01_scripts/$1 $2 {}
}

if [ "$STAGE" = "within" ]; then
    bash 01_scripts/02_fish_lists.sh
    cut -f1 02_raw_data/fish_table.tsv | xargs -P $PARALLEL -I {} bash 01_scripts/04_prepare_reads.sh {}
    for REF in $REFERENCES; do
        bash 01_scripts/03a_prepare_reference.sh $REF
        bash 01_scripts/03b_repetitive_kmers.sh $REF
        per_fish 05_align.sh $REF
        per_fish 06_sniffles_sample.sh $REF
        bash 01_scripts/07_sniffles_population.sh $REF
        per_fish 08_genotype_sample.sh $REF
        bash 01_scripts/09_filter_SVs.sh $REF
    done
fi

if [ "$STAGE" = "between" ]; then
    for REF in $REFERENCES; do
        bash 01_scripts/10a_assembly_compare.sh $REF
        python3 01_scripts/10b_classify_svs.py $REF
        bash 01_scripts/10c_filter_svs.sh $REF
    done
    for REF in $REFERENCES; do
        python3 01_scripts/10d_reciprocal_check.py $REF
    done
fi
