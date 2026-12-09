#!/bin/bash
# 02_fish_lists.sh
# Plan C: lists the fish to align to each reference.
# In : 02_raw_data/fish_table.tsv (fish, group, clade), 02_raw_data/references.tsv
# Out: 02_raw_data/samples_REF.txt, 02_raw_data/groups_REF.tsv for each reference
# Usage: bash 01_scripts/02_fish_lists.sh

N_SUBSET=10

FISH_TABLE=02_raw_data/fish_table.tsv
set -euo pipefail

make_list () {
    REF=$1
    ALL_FISH=$2
    SUBSET=$3

    rm -f 02_raw_data/groups_$REF.tsv
    for GROUP in $ALL_FISH; do
        awk -v g=$GROUP '$2 == g' $FISH_TABLE >> 02_raw_data/groups_$REF.tsv
    done
    for GROUP in $SUBSET; do
        awk -v g=$GROUP '$2 == g' $FISH_TABLE | head -n $N_SUBSET >> 02_raw_data/groups_$REF.tsv
    done
    cut -f1 02_raw_data/groups_$REF.tsv > 02_raw_data/samples_$REF.txt

    echo "$REF: $(wc -l < 02_raw_data/samples_$REF.txt) fish"
    cut -f2 02_raw_data/groups_$REF.tsv | sort | uniq -c
}

#         reference  groups: all fish                     groups: N_SUBSET fish
make_list rainbow    "rainbow athabasca WCT bull_trout"   ""
make_list WCT        "WCT"                                "rainbow athabasca bull_trout"
