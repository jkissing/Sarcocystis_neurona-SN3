#!/usr/bin/env python3
"""Screen raw reads (FASTA/FASTQ, optionally gzipped) for telomere-like tandem repeats.

Seed rule (same as the original S. neurona screen): a read is a hit for a motif
when it contains >= --copies uninterrupted copies of the motif or of its reverse
complement. For every hit read we also record the longest perfect tract (bp) and
whether that tract lies within --edge bp of either read end (a telomere should).

Outputs
  <prefix>.summary.tsv   one row per motif group
  <prefix>.hits.tsv      one row per (read, motif) hit
  <prefix>.hits.fa       hit reads (for mapping back to the assembly)
"""
from __future__ import annotations

import argparse
import gzip
import re
import sys
from collections import defaultdict
from multiprocessing import Pool

# group -> forward motifs (reverse complements are added automatically)
GROUPS = {
    "coccidian_TTTAGGG": ["TTTAGGG"],
    "plasmodium_TTCAGGG": ["TTCAGGG"],
    "cryptosporidium_TTTAGG": ["TTTAGG"],
    "vertebrate_TTAGGG": ["TTAGGG"],
    "insect_TTAGG": ["TTAGG"],
}

COMP = str.maketrans("ACGT", "TGCA")


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


MOTIFS = []  # (group, motif_as_written, seed, regex)
for g, ms in GROUPS.items():
    for m in ms:
        for strand, mm in (("+", m), ("-", rc(m))):
            MOTIFS.append((g, mm, strand))


def build(copies):
    out = []
    for g, mm, strand in MOTIFS:
        out.append((g, mm, strand, mm * copies, re.compile(f"(?:{mm})+")))
    return out


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def records(path):
    with opener(path) as fh:
        first = fh.readline()
        if not first:
            return
        if first.startswith("@"):
            name = first
            while name:
                seq = fh.readline().strip()
                fh.readline()
                fh.readline()
                yield name[1:].split()[0], seq
                name = fh.readline()
        else:
            name, chunks = first[1:].split()[0], []
            for line in fh:
                if line.startswith(">"):
                    yield name, "".join(chunks)
                    name, chunks = line[1:].split()[0], []
                else:
                    chunks.append(line.strip())
            yield name, "".join(chunks)


SPEC = None
EDGE = 500


def init(copies, edge):
    global SPEC, EDGE
    SPEC = build(copies)
    EDGE = edge


def work(batch):
    n = len(batch)
    bases = 0
    hits = []
    for name, seq in batch:
        seq = seq.upper()
        L = len(seq)
        bases += L
        for g, mm, strand, seed, rx in SPEC:
            if seed in seq:
                best = max(rx.finditer(seq), key=lambda m: m.end() - m.start())
                s, e = best.start(), best.end()
                terminal = s <= EDGE or (L - e) <= EDGE
                hits.append((name, L, g, mm, strand, e - s, s, e, int(terminal), seq))
    return n, bases, hits


def batches(path, size=2000):
    b = []
    for r in records(path):
        b.append(r)
        if len(b) >= size:
            yield b
            b = []
    if b:
        yield b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("reads")
    ap.add_argument("prefix")
    ap.add_argument("--copies", type=int, default=3)
    ap.add_argument("--edge", type=int, default=500)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--label", default="")
    a = ap.parse_args()

    total = bases = 0
    per_group_reads = defaultdict(set)
    per_motif_reads = defaultdict(set)
    terminal_reads = defaultdict(set)
    long_reads = defaultdict(set)  # tract >= 100 bp
    max_tract = defaultdict(int)
    any_hit = set()
    seqs = {}

    with open(a.prefix + ".hits.tsv", "w") as ht, Pool(a.threads, init, (a.copies, a.edge)) as pool:
        ht.write("read\tread_len\tgroup\tmotif\tstrand\ttract_bp\ttract_start\ttract_end\tterminal\n")
        for n, b, hits in pool.imap(work, batches(a.reads), chunksize=4):
            total += n
            bases += b
            for name, L, g, mm, strand, tl, s, e, term, seq in hits:
                ht.write(f"{name}\t{L}\t{g}\t{mm}\t{strand}\t{tl}\t{s}\t{e}\t{term}\n")
                per_group_reads[g].add(name)
                per_motif_reads[mm].add(name)
                any_hit.add(name)
                seqs[name] = seq
                if term:
                    terminal_reads[g].add(name)
                if tl >= 100:
                    long_reads[g].add(name)
                max_tract[g] = max(max_tract[g], tl)
            if total % 500000 < 2000:
                print(f"{a.reads}: {total:,} reads", file=sys.stderr, flush=True)

    with open(a.prefix + ".hits.fa", "w") as fa:
        for k, v in seqs.items():
            fa.write(f">{k}\n{v}\n")

    with open(a.prefix + ".summary.tsv", "w") as out:
        out.write("dataset\tgroup\tmotif_fwd\ttotal_reads\ttotal_bases\thit_reads\thits_per_million\t"
                  "fwd_strand_reads\trev_strand_reads\tterminal_hit_reads\ttract_ge100bp_reads\tmax_tract_bp\n")
        for g, ms in GROUPS.items():
            m = ms[0]
            hr = len(per_group_reads[g])
            out.write(f"{a.label}\t{g}\t{m}\t{total}\t{bases}\t{hr}\t{hr / total * 1e6 if total else 0:.3f}\t"
                      f"{len(per_motif_reads[m])}\t{len(per_motif_reads[rc(m)])}\t{len(terminal_reads[g])}\t"
                      f"{len(long_reads[g])}\t{max_tract[g]}\n")
        out.write(f"{a.label}\tANY\t-\t{total}\t{bases}\t{len(any_hit)}\t"
                  f"{len(any_hit) / total * 1e6 if total else 0:.3f}\t-\t-\t-\t-\t-\n")
    print(f"done {a.reads}: {total:,} reads, {len(any_hit):,} hit reads", file=sys.stderr)


if __name__ == "__main__":
    main()
