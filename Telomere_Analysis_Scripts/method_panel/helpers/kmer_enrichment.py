#!/usr/bin/env python3
"""Fold enrichment of terminal-window k-mers relative to genome-wide abundance.

enrichment = (end_count / end_kmers_total) / (genome_count / genome_kmers_total)
Also reports the KMC genome count for the same k-mer (cross-check with jellyfish),
whether the k-mer is a telomeric array (TTTAGGG / TTAGGG / variants, either strand),
and its simplest repeat unit. Top 200 by enrichment * end_count are written.

Usage: kmer_enrichment.py ends_dump.txt genome_query.txt kmc_dump.txt ends.fa genome.fa label k
"""
import sys

ends_dump, gq, kmc_dump, ends_fa, genome_fa, label, k = sys.argv[1:8]
k = int(k)
COMP = str.maketrans("ACGT", "TGCA")


def canon(s):
    r = s.translate(COMP)[::-1]
    return min(s, r)


def total_kmers(fa):
    n, cur = 0, 0
    for line in open(fa):
        if line.startswith(">"):
            n += max(0, cur - k + 1)
            cur = 0
        else:
            cur += len(line.strip())
    return n + max(0, cur - k + 1)


def unit(s):
    for p in range(1, 13):
        u = s[:p]
        if (u * (len(s) // p + 2))[:len(s)] == s:
            return u
    for p in range(1, 13):  # allow rotation start
        for o in range(p):
            u = s[o:o + p]
            t = (u * (len(s) // p + 3))
            if s in t:
                return u
    return ""


TELO = ["TTTAGGG", "TTAGGG", "TTCAGGG", "TTTAGG", "TTGGTG", "TGTGGG"]


def telo(s):
    for m in TELO:
        for mm in (m, m.translate(COMP)[::-1]):
            if mm * 2 in s:
                return m
    return ""


end = {}
for line in open(ends_dump):
    km, c = line.split()
    end[km] = int(c)
gen = {}
for line in open(gq):
    km, c = line.split()
    gen[km] = int(c)
kmc = {}
want = set(canon(x) for x in end)
for line in open(kmc_dump):
    km, c = line.split()
    ck = canon(km)
    if ck in want:
        kmc[ck] = int(c)

Te, Tg = total_kmers(ends_fa), total_kmers(genome_fa)
rows = []
for km, ec in end.items():
    gc = gen.get(km, 0)
    if gc == 0:
        continue
    enr = (ec / Te) / (gc / Tg)
    rows.append((enr * ec, km, ec, gc, kmc.get(canon(km), 0), enr))
rows.sort(reverse=True)
print("assembly\tk\tkmer\tend_count\tgenome_count_jellyfish\tgenome_count_kmc\tfold_enrichment\t"
      "share_of_genome_copies_at_ends\trepeat_unit\ttelomeric_motif")
for score, km, ec, gc, kc, enr in rows[:200]:
    print(f"{label}\t{k}\t{km}\t{ec}\t{gc}\t{kc}\t{enr:.2f}\t{ec / gc:.3f}\t{unit(km)}\t{telo(km)}")
