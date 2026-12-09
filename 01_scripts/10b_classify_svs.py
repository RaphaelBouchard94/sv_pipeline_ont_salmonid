#!/usr/bin/env python3
# 10b_classify_svs.py
# Classifies each SV of one reference: status per group, SD/SP/SSP per pair of groups,
# phylogenetic filter, and two whole-genome duplication flags.
# In : 09_filtered/REF/SVs_filtered.vcf.gz, 02_raw_data/groups_REF.tsv,
#      10_interspecific/REF/assembly/homeolog_blocks.bed (from 10a)
# Out: 10_interspecific/REF/SVs_classified.tsv, one line per SV
# Usage: python3 01_scripts/10b_classify_svs.py REF

import gzip
import sys
import itertools

MAX_ERROR_RATE = 0.1
MAX_MISSING = 0.5
MIN_TESTABLE_GROUPS = 2
HET_EXCESS = 0.9

ref = sys.argv[1]
vcf_file = "09_filtered/" + ref + "/SVs_filtered.vcf.gz"
groups_file = "02_raw_data/groups_" + ref + ".tsv"
homeolog_file = "10_interspecific/" + ref + "/assembly/homeolog_blocks.bed"
out_file = "10_interspecific/" + ref + "/SVs_classified.tsv"

group_of = {}
clade_of = {}
for line in open(groups_file):
    fish, group, clade = line.split()
    group_of[fish] = group
    clade_of[group] = clade
groups = sorted(clade_of)
pairs = list(itertools.combinations(groups, 2))

homeologs = []
for line in open(homeolog_file):
    chrom, start, end = line.split()[:3]
    homeologs.append((chrom, int(start), int(end)))


def copies(gt):
    if "." in gt:
        return None
    return gt.replace("|", "/").split("/").count("1")


def status(genotypes):
    known = [g for g in genotypes if g is not None]
    if len(known) == 0 or len(known) < (1 - MAX_MISSING) * len(genotypes):
        return "not_testable"
    errors = int(MAX_ERROR_RATE * len(known))
    carriers = sum(g > 0 for g in known)
    not_homozygous = sum(g < 2 for g in known)
    if carriers <= errors:
        return "absent"
    if not_homozygous <= errors:
        return "fixed"
    return "polymorphic"


def pair_class(a, b):
    if a == "not_testable" or b == "not_testable":
        return "not_testable"
    if {a, b} == {"fixed", "absent"}:
        return "SD"
    if a == "polymorphic" and b == "polymorphic":
        return "SSP"
    if a == "polymorphic" or b == "polymorphic":
        return "SP"
    return "both_" + a


def in_homeolog(chrom, start, end):
    for c, s, e in homeologs:
        if c == chrom and s < end and e > start:
            return True
    return False


out = open(out_file, "w")
header = ["chrom", "pos", "end", "id", "svtype", "svlen"]
header += [g + "_af" for g in groups]
header += [g + "_status" for g in groups]
header += [a + "_vs_" + b for a, b in pairs]
header += ["phylo_filter", "homeolog_block", "het_share"]
out.write("\t".join(header) + "\n")

for line in gzip.open(vcf_file, "rt"):
    if line.startswith("##"):
        continue
    fields = line.rstrip("\n").split("\t")
    if line.startswith("#CHROM"):
        fish_names = fields[9:]
        continue

    chrom, pos, sv_id = fields[0], int(fields[1]), fields[2]
    info = dict(x.split("=") for x in fields[7].split(";") if "=" in x)
    end = int(info.get("END", pos))

    genotypes = {g: [] for g in groups}
    for fish, sample in zip(fish_names, fields[9:]):
        if fish in group_of:
            genotypes[group_of[fish]].append(copies(sample.split(":")[0]))

    st = {g: status(genotypes[g]) for g in groups}
    if sum(st[g] != "not_testable" for g in groups) < MIN_TESTABLE_GROUPS:
        continue

    af = {}
    for g in groups:
        known = [x for x in genotypes[g] if x is not None]
        af[g] = "%.2f" % (sum(known) / (2 * len(known))) if known else "NA"

    polymorphic_clades = {clade_of[g] for g in groups if st[g] == "polymorphic"}
    phylo = "remove" if len(polymorphic_clades) > 1 else "keep"

    all_known = [x for g in groups for x in genotypes[g] if x is not None]
    het_share = sum(x == 1 for x in all_known) / len(all_known)

    row = [chrom, str(pos), str(end), sv_id, info.get("SVTYPE", "NA"), info.get("SVLEN", "NA")]
    row += [af[g] for g in groups]
    row += [st[g] for g in groups]
    row += [pair_class(st[a], st[b]) for a, b in pairs]
    row += [phylo, str(in_homeolog(chrom, pos, end)), "%.2f" % het_share]
    out.write("\t".join(row) + "\n")

out.close()
