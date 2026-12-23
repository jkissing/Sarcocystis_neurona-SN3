#!/usr/bin/env python3
"""Summarise an all-vs-all self PAF: how much self-similarity sits at contig ends.

For every alignment (self-hits of a contig on its own identical coordinates are dropped)
both the query and target intervals are classed as terminal (within EDGE bp of an end)
or internal. Reports per contig: aligned bp terminal/internal and partners; and a
genome-level enrichment = (terminal aligned bp / terminal bp available) /
(internal aligned bp / internal bp available).
Usage: summarise_self_alignment.py ava.paf label EDGE > summary.tsv
"""
import sys
from collections import defaultdict

paf, label, edge = sys.argv[1], sys.argv[2], int(sys.argv[3])
clen = {}
term = defaultdict(int)
inter = defaultdict(int)
partners = defaultdict(set)


def add(ctg, L, s, e):
    clen[ctg] = L
    t5 = max(0, min(e, edge) - s)
    t3 = max(0, e - max(s, L - edge))
    t = min(e - s, t5 + t3)
    term[ctg] += t
    inter[ctg] += (e - s) - t


with open(paf) as fh:
    for line in fh:
        f = line.split("\t")
        q, ql, qs, qe, t, tl, ts, te = f[0], int(f[1]), int(f[2]), int(f[3]), f[5], int(f[6]), int(f[7]), int(f[8])
        if q == t and qs == ts and qe == te:
            continue
        add(q, ql, qs, qe)
        add(t, tl, ts, te)
        if q != t:
            partners[q].add(t)
            partners[t].add(q)

print("assembly\tcontig\tlength\taligned_terminal_bp\taligned_internal_bp\tpartner_contigs")
tot_t = tot_i = avail_t = avail_i = 0
for c, L in clen.items():
    print(f"{label}\t{c}\t{L}\t{term[c]}\t{inter[c]}\t{len(partners[c])}")
    at = min(L, 2 * edge)
    tot_t += term[c]
    tot_i += inter[c]
    avail_t += at
    avail_i += L - at
enr = (tot_t / avail_t) / (tot_i / avail_i) if tot_i and avail_i and avail_t else float("nan")
print(f"{label}\t__GENOME__\t{avail_t + avail_i}\t{tot_t}\t{tot_i}\tterminal_enrichment={enr:.3f}")
