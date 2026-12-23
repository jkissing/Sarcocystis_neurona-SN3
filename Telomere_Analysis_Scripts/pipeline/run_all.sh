#!/usr/bin/env bash
# Telomere screen of three Sarcocystis assemblies and their long-read data.
# Usage: BASE=/path/to/workdir SNV=/path/to/sn3_data bash pipeline/run_all.sh
set -uo pipefail
S=$(cd "$(dirname "$0")/.." && pwd)          # Telomere_Analysis_Scripts/
BASE=${BASE:-$HOME/scalchasi_telomere}       # working dir (data + results)
SNV=${SNV:-$HOME/from_pgml02/sneurona_telomere_validation}   # SN3 v2 assembly, reads, TeloSearchLR
E=$HOME/miniconda3/envs/pgml/bin
T=24
cd "$BASE"
mkdir -p results/{assembly,reads,mapping,tidk,telosearch} logs

declare -A ASM=(
  [Scal_Giessen16]=$BASE/assembly/CAXOTS01.fasta.gz
  [Sneu_SN3v2]=$SNV/sneurona_assembly_renamed.fsa
  [Sneu_SN1]=$BASE/sn1/GCA_000875885.1.fasta.gz
)

## 1. Assembly scans ---------------------------------------------------------
for a in "${!ASM[@]}"; do
  python3 $S/core/telo_assembly_scan.py "${ASM[$a]}" results/assembly/$a --label $a
  # tidk de novo: most frequent 5-12 mers repeated at contig ends
  zcat -f "${ASM[$a]}" > results/tidk/$a.fa
  $E/tidk explore -f results/tidk/$a.fa -o $a -d results/tidk -m 5 -x 12 -t 5 --distance 20000 \
     > results/tidk/$a.explore.txt 2> logs/tidk_$a.log
  rm results/tidk/$a.fa
done
echo ASSEMBLY_DONE

## 2. Re-screen S. neurona SN3 raw reads (confirmation of the August screen) --
# Platforms (ENA, BioProject PRJNA1156086): SRR30909100 & -103 PacBio Sequel II, -104 ONT MinION,
# -101/-102 Illumina NextSeq. PacBio runs must be dumped with fastq-dump (fasterq-dump refuses them).
[ -s reads/SRR30909103.fastq ] || { (cd sra && prefetch SRR30909103 -O . && \
   fastq-dump --outdir ../reads SRR30909103/SRR30909103.sra*) > logs/srr103.log 2>&1; }
declare -A RD=(
  [Sneu_SN3_SRR30909100_PacBio]=$SNV/reads/SRR30909100_1.fastq
  [Sneu_SN3_SRR30909104_ONT]=$SNV/results/SRR30909104_1.fasta
  [Sneu_SN3_SRR30909103_PacBio]=$BASE/reads/SRR30909103.fastq
)
for r in "${!RD[@]}"; do
  [ -s "${RD[$r]}" ] && python3 $S/core/telo_read_scan.py "${RD[$r]}" results/reads/$r --label $r --threads $T 2> logs/scan_$r.log
done
echo SN3_READS_DONE

## 3. S. calchasi HiFi reads (wait for download) ---------------------------
[ -s reads/ERR13446437.fastq ] || { (cd sra && prefetch --max-size 60G ERR13446437 -O . && \
   fastq-dump --outdir ../reads ERR13446437/ERR13446437.sra*) > logs/getreads.log 2>&1; }
HIFI=reads/ERR13446437.fastq
python3 $S/core/telo_read_scan.py "$HIFI" results/reads/Scal_ERR13446437_HiFi --label Scal_ERR13446437_HiFi --threads $T 2> logs/scan_scal.log
echo SCAL_READS_DONE

## 4. Map telomere-hit reads back to assemblies --------------------------------
map() { # reads.fa preset assembly_label out
  $E/minimap2 -x $2 -c --secondary=no -t $T "${ASM[$3]}" "$1" > results/mapping/$4.paf 2> /dev/null
}
map results/reads/Scal_ERR13446437_HiFi.hits.fa map-hifi Scal_Giessen16 Scal_HiFi_to_Scal
for r in Sneu_SN3_SRR30909100_PacBio Sneu_SN3_SRR30909104_ONT Sneu_SN3_SRR30909103_PacBio; do
  [ -s results/reads/$r.hits.fa ] || continue
  p=map-ont; [[ $r == *PacBio* ]] && p=map-pb
  map results/reads/$r.hits.fa $p Sneu_SN3v2 ${r}_to_SN3v2
  map results/reads/$r.hits.fa $p Sneu_SN1   ${r}_to_SN1
done
echo MAPPING_DONE

## 5. TeloSearchLR de novo terminal-repeat ranking on S. calchasi HiFi ---------
# 5 Gb random subsample of reads >= 2 kb, same settings as the S. neurona run
$E/seqkit seq -m 2000 "$HIFI" | $E/seqkit sample -p 0.15 -s 11 | $E/seqkit fq2fa > results/telosearch/Scal_HiFi_sub.fa
( cd results/telosearch && PATH=$SNV/TideHunter/bin:$PATH $BASE/venv/bin/python $SNV/TeloSearchLR/TeloSearchLR.py \
    -f Scal_HiFi_sub.fa -k 4 -K 20 -t 1000 -m 1 -M 100 -n 6000 -c $T ) > logs/telosearch.log 2>&1
echo ALL_DONE
