# Structural variants in salmonids: ONT pipeline

Nanopore reads → structural variants (SVs) for each reference genome, then a comparison
between groups. The aim: SVs of westslope cutthroat trout (WCT) compared with rainbow trout
and with Athabasca rainbow trout. Bull trout serve only as the outgroup for the
phylogenetic filter. Runs on one lab computer (64 cores, 252 GB RAM).

Every script is run from the top folder. It reads from one numbered folder, writes to the
next, and logs to `00_archive/`. Scripts used for several references take the reference name
first (`rainbow` or `WCT`). Background for steps 3a to 9: *Structural variant
pipeline: a step-by-step guide*.

## Install

```bash
conda env create -f 01_scripts/environment.yml
conda activate salmonid_sv
```

## Folders

Everything sits in a numbered folder. Results for each reference go in a subfolder named
after it.

```
salmonid_sv_pipeline/
  00_archive/        logs of every step
  01_scripts/        scripts, this README, environment.yml
  02_raw_data/       FISH.bam (dorado) or FISH.fastq.gz
                     fish_table.tsv      fish, group, clade (you fill it in)
                     references.tsv      reference, NCBI accession, compared with in 10a
                     samples_REF.txt, groups_REF.tsv   fish of each reference (step 2)
  03_reference/      rainbow/  WCT/
  04_reads/          FISH.fastq.gz, once per fish
  05_bam/            rainbow/  WCT/
  06_sniffles/       rainbow/  WCT/
  07_population/     rainbow/  WCT/
  08_genotyped/      rainbow/  WCT/
  09_filtered/       rainbow/  WCT/
  10_interspecific/  rainbow/  WCT/   (each with assembly/ from 10a)
```

| Reference | Accession | Fish (plan C) | 10a compares with |
|---|---|---|---|
| rainbow | GCF_057628025.1 | all fish | WCT |
| WCT | GCF_045791955.1 | all WCT, 10 rainbow, 10 Athabasca, 10 bull trout | rainbow |

Bull trout are aligned to both trout references, so the phylogenetic filter can judge SVs on
both. A char reference (Arctic charr, GCF_045679555.1) is not needed for this aim; add a
`charr` line to references.tsv and to 02_fish_lists.sh to study bull trout's own SVs.

`fish_table.tsv` holds four example lines: replace them with your fish. Groups are
`rainbow`, `athabasca`, `WCT`, `bull_trout`; clades are `Oncorhynchus` and `Salvelinus`.
A fish's subset place is its order in the table: the first 10 of a group are used on the
other references.

## Order

```bash
bash 01_scripts/run_all.sh within     # steps 2 to 9 for every reference
bash 01_scripts/run_all.sh between    # step 10 for every reference, once "within" is done
```

Start them inside `tmux` or with `nohup` so they keep running after you log out.

## Stage 1: within species (steps 2 to 9)

| Script | Runs | Does |
|---|---|---|
| 02_fish_lists.sh | once | fish of each reference (plan C) |
| 03a_prepare_reference.sh REF | per reference | downloads the genome, lists chromosomes |
| 03b_repetitive_kmers.sh REF | per reference | frequent 15-mers for Winnowmap |
| 04_prepare_reads.sh [FISH] | per fish | FASTQ, ≥ 1 kb, ≥ Q10, keeps methylation tags |
| 05_align.sh REF [FISH] | per fish | Winnowmap, sorted BAM, alignment_summary.tsv |
| 06_sniffles_sample.sh REF [FISH] | per fish | Sniffles2 candidates (.snf) |
| 07_sniffles_population.sh REF | per reference | all fish called together |
| 08_genotype_sample.sh REF [FISH] | per fish | every SV genotyped again in each fish |
| 09_filter_SVs.sh REF | per reference | merge, seven filters, summary.txt |

Example for one fish: `bash 01_scripts/05_align.sh WCT WCT_012`. `run_all.sh` runs 4 fish at
a time with 16 threads each. Step 9 has `MAX_MISSING=1` because step 10b checks missing
genotypes per group; set it to 0.5 for a within-species analysis.

## Stage 2: between species (step 10)

| Script | Does |
|---|---|
| 10a_assembly_compare.sh REF | REF genome vs its pair: chromosome groups, NUCmer, SyRI, plotsr, homeolog blocks of REF |
| 10a_pair_chromosomes.py | called by 10a: groups chromosomes that belong together |
| 10b_classify_svs.py REF | status per group, SD/SP/SSP per pair, phylogenetic filter, WGD flags |
| 10c_filter_svs.sh REF | splits the SVs into kept, phylo-removed and WGD-flagged VCFs |
| 10d_reciprocal_check.py REF | reverse check: is each SV also found, with the opposite type, on the paired reference? |

10a needs step 3a done for both genomes. SyRI needs the same chromosome names and number in
both genomes, but WCT and rainbow trout differ by 5 fissions and 1 fusion.
10a first aligns the two genomes with minimap2, then groups chromosomes that share most of
their alignment (`chromosome_groups.tsv`). One rainbow chromosome and the two WCT chromosomes
it split into form one group; the same goes for a fusion. Each group becomes one joined
chromosome (`group01`, `group02`...) in both genomes, with 100 N between pieces and pieces
reversed where needed. SyRI then compares groups. Positions in the SyRI output are on these
joined chromosomes; `chromosome_groups.tsv` gives the order of the pieces. Expect some
rearrangement calls at the joins.

In 10b, each group tolerates genotyping errors in 10% of its genotyped fish, rounded down
(`MAX_ERROR_RATE`): 5 errors in 50 fish, 1 in 10, none under 10. Mostly these are 0/1 calls
in fish that are really 1/1.

10d runs after 10b is done for every reference. It lifts the SVs of the paired reference over
to REF through the 10a alignment, then looks for one within 500 bp, of the opposite type
(DEL against INS or DUP, INV against INV) and of similar length (within 30%). Each SV is
`confirmed` (found both ways), `one_sided` (the region aligns, but no matching SV) or
`not_testable` (the region does not align between the two genomes).

## Tested

- Steps 3a, 5, 8 and 9 were tested on toy data earlier, with stand-in Winnowmap and Sniffles.
- The whole `run_all.sh within` and `between` flow ran with stand-in programs on 4 made-up
  fish. Every file landed in the right numbered folder.
- 10b and 10c ran on a toy VCF with known patterns, and each SV went to the expected set.
- 10a's chromosome grouping ran on a made-up alignment with a one-to-one pair, a fission (one
  piece reversed) and a fusion: three groups, correct order and orientation.
- 10d ran on made-up SVs: a deletion matched to an insertion, an inversion matched across a
  reversed alignment, one SV with no partner (one_sided) and one outside the alignment
  (not_testable).
- Not run yet: real Winnowmap, meryl, chopper, Sniffles, `datasets`, MUMmer, SyRI, plotsr.
