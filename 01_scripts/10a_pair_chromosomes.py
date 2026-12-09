#!/usr/bin/env python3
# 10a_pair_chromosomes.py
# Groups the chromosomes of two genomes that belong together (one-to-one, a fission or a fusion),
# so that SyRI gets the same number of chromosomes, with the same names, in both genomes.
# In : PAF of the query genome aligned to the reference genome (minimap2 -c), both .fai files
# Out: a table on stdout: group, genome (ref or qry), chromosome, strand (+ or -)
# Usage: python3 01_scripts/10a_pair_chromosomes.py QRY_on_REF.paf REF.fa.fai QRY.fa.fai > pairs.tsv

import sys

MIN_MAPQ = 20
MIN_SHARE = 0.2

paf_file, ref_fai, qry_fai = sys.argv[1:4]

ref_chroms = [line.split()[0] for line in open(ref_fai)]
qry_chroms = [line.split()[0] for line in open(qry_fai)]
ref_length = {line.split()[0]: int(line.split()[1]) for line in open(ref_fai)}

aligned = {}
plus = {}
position = {}
for line in open(paf_file):
    f = line.split("\t")
    q, strand, t = f[0], f[4], f[5]
    t_middle = (int(f[7]) + int(f[8])) / 2
    length, mapq = int(f[10]), int(f[11])
    if mapq < MIN_MAPQ:
        continue
    aligned[(q, t)] = aligned.get((q, t), 0) + length
    plus[q] = plus.get(q, 0) + (length if strand == "+" else -length)
    position.setdefault(q, []).append((t, t_middle, length))

links = []
for q in qry_chroms:
    total = sum(n for (qq, t), n in aligned.items() if qq == q)
    for (qq, t), n in aligned.items():
        if qq == q and n >= MIN_SHARE * total:
            links.append((q, t))
for t in ref_chroms:
    total = sum(n for (q, tt), n in aligned.items() if tt == t)
    for (q, tt), n in aligned.items():
        if tt == t and n >= MIN_SHARE * total and (q, t) not in links:
            links.append((q, t))

group_of = {}
for q, t in links:
    a, b = "qry:" + q, "ref:" + t
    ga, gb = group_of.get(a, {a}), group_of.get(b, {b})
    merged = ga | gb
    for member in merged:
        group_of[member] = merged

groups = []
for t in ref_chroms:
    g = group_of.get("ref:" + t)
    if g and g not in groups:
        groups.append(g)

for i, g in enumerate(groups, start=1):
    name = "group%02d" % i
    refs = [t for t in ref_chroms if "ref:" + t in g]
    offset = {}
    start = 0
    for t in refs:
        offset[t] = start
        start += ref_length[t]

    def place(q):
        hits = [(offset[t] + mid, n) for t, mid, n in position[q] if t in offset]
        return sum(x * n for x, n in hits) / sum(n for x, n in hits)

    qrys = sorted([q for q in qry_chroms if "qry:" + q in g], key=place)
    for t in refs:
        print(name, "ref", t, "+", sep="\t")
    for q in qrys:
        print(name, "qry", q, "+" if plus[q] >= 0 else "-", sep="\t")

left_out = [c for c in ref_chroms if "ref:" + c not in group_of] + [c for c in qry_chroms if "qry:" + c not in group_of]
print("Groups: %d. Chromosomes without a partner (left out): %s" % (len(groups), " ".join(left_out) or "none"), file=sys.stderr)
