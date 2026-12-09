#!/usr/bin/env python3
# 10d_reciprocal_check.py
# Reverse check: an SV found on REF should also be found, with the opposite type, on the paired
# reference QRY (a deletion on one is an insertion on the other). The SVs of QRY are lifted over
# to REF coordinates through the genome alignment of 10a, then matched to the SVs of REF.
# In : 10_interspecific/REF/SVs_classified.tsv, 10_interspecific/QRY/SVs_classified.tsv (10b),
#      10_interspecific/REF/assembly/QRY_on_REF.paf (10a)
# Out: 10_interspecific/REF/SVs_reciprocal.tsv: the 10b table plus three columns
#      reciprocal (confirmed, one_sided, not_testable), match_id, match_pos_on_qry
# Usage: python3 01_scripts/10d_reciprocal_check.py REF

import sys
import re
import bisect

MAX_DISTANCE = 500
MIN_LENGTH_RATIO = 0.7
MIN_MAPQ = 20
OPPOSITE = {"DEL": ["INS", "DUP"], "INS": ["DEL"], "DUP": ["DEL"], "INV": ["INV"]}

ref = sys.argv[1]
qry = [line.split()[2] for line in open("02_raw_data/references.tsv") if line.split()[0] == ref][0]
ref_table = "10_interspecific/" + ref + "/SVs_classified.tsv"
qry_table = "10_interspecific/" + qry + "/SVs_classified.tsv"
paf_file = "10_interspecific/" + ref + "/assembly/" + qry + "_on_" + ref + ".paf"
out_file = "10_interspecific/" + ref + "/SVs_reciprocal.tsv"


def read_table(path):
    lines = open(path).read().splitlines()
    header = lines[0].split("\t")
    return header, [dict(zip(header, line.split("\t"))) for line in lines[1:]]


by_query = {}
by_target = {}
for line in open(paf_file):
    f = line.rstrip("\n").split("\t")
    if int(f[11]) < MIN_MAPQ:
        continue
    cigar = [x for x in f[12:] if x.startswith("cg:Z:")][0][5:]
    a = {"q": f[0], "qstart": int(f[2]), "qend": int(f[3]), "strand": f[4],
         "t": f[5], "tstart": int(f[7]), "tend": int(f[8]),
         "cigar": re.findall(r"(\d+)([MIDNX=])", cigar)}
    by_query.setdefault(a["q"], []).append(a)
    by_target.setdefault(a["t"], []).append(a)


def lift(chrom, pos):
    p = pos - 1
    hits = [a for a in by_query.get(chrom, []) if a["qstart"] <= p < a["qend"]]
    if not hits:
        return None
    a = max(hits, key=lambda a: a["qend"] - a["qstart"])
    t = a["tstart"]
    q = a["qstart"] if a["strand"] == "+" else a["qend"]
    for n, op in a["cigar"]:
        n = int(n)
        if op == "D":
            t += n
            continue
        if a["strand"] == "+":
            if q <= p < q + n:
                return a["t"], (t + p - q if op != "I" else t) + 1
            q += n
        else:
            if q - n <= p < q:
                return a["t"], (t + q - 1 - p if op != "I" else t) + 1
            q -= n
        if op != "I":
            t += n
    return None


def covered(chrom, pos):
    return any(a["tstart"] < pos <= a["tend"] for a in by_target.get(chrom, []))


header, ref_svs = read_table(ref_table)
qh, qry_svs = read_table(qry_table)

lifted = {}
for sv in qry_svs:
    new = lift(sv["chrom"], int(sv["pos"]))
    if new:
        chrom, pos = new
        lifted.setdefault(chrom, []).append((pos, sv))
for chrom in lifted:
    lifted[chrom].sort(key=lambda x: x[0])

out = open(out_file, "w")
out.write("\t".join(header + ["reciprocal", "match_id", "match_pos_on_qry"]) + "\n")
counts = {}
for sv in ref_svs:
    pos = int(sv["pos"])
    length = abs(int(sv["svlen"])) if sv["svlen"] not in ("NA", "") else 0
    candidates = lifted.get(sv["chrom"], [])
    starts = [x[0] for x in candidates]
    first = bisect.bisect_left(starts, pos - MAX_DISTANCE)
    last = bisect.bisect_right(starts, pos + MAX_DISTANCE)

    best = None
    for qpos, other in candidates[first:last]:
        if other["svtype"] not in OPPOSITE.get(sv["svtype"], []):
            continue
        other_length = abs(int(other["svlen"])) if other["svlen"] not in ("NA", "") else 0
        if length and other_length and min(length, other_length) / max(length, other_length) < MIN_LENGTH_RATIO:
            continue
        if best is None or abs(qpos - pos) < abs(best[0] - pos):
            best = (qpos, other)

    if best:
        result = ["confirmed", best[1]["id"], best[1]["chrom"] + ":" + best[1]["pos"]]
    elif covered(sv["chrom"], pos):
        result = ["one_sided", ".", "."]
    else:
        result = ["not_testable", ".", "."]
    counts[result[0]] = counts.get(result[0], 0) + 1
    out.write("\t".join([sv[h] for h in header] + result) + "\n")
out.close()

print(ref, "vs", qry, counts)
