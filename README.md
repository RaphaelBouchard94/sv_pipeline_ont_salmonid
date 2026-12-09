# Structural variants in salmonids: ONT pipeline

This pipeline processes ONT reads and outputs stuctural variants for salmonids.
It takes as an input either an unaligned dorado BAM or a FASTQ. It then aligns
the reads with Winnowmap (map-ont). Finally, it uses Sniffles2 to call SVs.

The scripts starting with 10 are for specific comparison of SV across salmonids
species. They are still in development.

Every script is run from the top folder. It reads from one numbered folder, writes to the
next, and logs to `00_archive/`. Scripts used for several references take the reference name
first (`rainbow` or `WCT`). 

## Install

```bash
conda env create -f 01_scripts/environment.yml
conda activate salmonid_sv
```

## Folders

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

| Reference | Accession | Fish used for analysis | 10a compares with |
|---|---|---|---|
| rainbow | GCF_057628025.1 | all fish | WCT |
| WCT | GCF_045791955.1 | all WCT, 10 rainbow, 10 Athabasca, 10 bull trout | rainbow |

Bull trout are aligned to both trout references, so the phylogenetic filter can judge SVs on
both. 

`fish_table.tsv` holds four example lines: replace them with sample id. Groups are
`rainbow`, `athabasca`, `WCT`, `bull_trout`; clades are `Oncorhynchus` and `Salvelinus`.

## Order

```bash
bash 01_scripts/run_all.sh within     # steps 2 to 9 for every reference
bash 01_scripts/run_all.sh between    # step 10 for every reference, once "within" is done
```

Start them inside `tmux`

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

10d runs after 10b is done for every reference. It lifts the SVs of the paired reference over
to REF through the 10a alignment, then looks for one within 500 bp, of the opposite type
(DEL against INS or DUP, INV against INV) and of similar length (within 30%). Each SV is
`confirmed` (found both ways), `one_sided` (the region aligns, but no matching SV) or
`not_testable` (the region does not align between the two genomes).
