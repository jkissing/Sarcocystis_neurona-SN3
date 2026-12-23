#!/usr/bin/env bash
# Run the full telomere-determination method panel (01-10) on every assembly.
# Usage: BASE=/path/to/workdir SNV=/path/to/sn3_data bash method_panel/run_methods.sh
# Tools come from the conda env 'telo' (trf jellyfish kmc quartet repeatmasker miniprot
# mummer4 muscle minimap2 tidk tidehunter seqkit).
set -uo pipefail
BASE=${BASE:-$HOME/scalchasi_telomere}
SNV=${SNV:-$HOME/from_pgml02/sneurona_telomere_validation}
export PATH=$HOME/miniconda3/envs/telo/bin:$PATH
export QUARTET=$HOME/miniconda3/envs/quartet/bin/quartet
M=$(cd "$(dirname "$0")" && pwd)
S=$(cd "$M/.." && pwd)
R=$BASE/results/methods
T=24
cd "$BASE"
mkdir -p "$R" logs assembly

# T. gondii positive control (high-quality assembly, sequences >= 100 kb)
TG=assembly/Tgon_GCA_049996585.1.ge100kb.fa
if [ ! -s "$TG" ]; then
  curl -sL "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_049996585.1/download?include_annotation_type=GENOME_FASTA" -o assembly/tg.zip
  unzip -o -q assembly/tg.zip -d assembly/tg && seqkit seq -m 100000 assembly/tg/ncbi_dataset/data/GCA_049996585.1/*.fna > "$TG"
fi

declare -A ASM=(
  [Scal_Giessen16]=$BASE/assembly/CAXOTS01.fasta.gz
  [Sneu_SN3v2]=$SNV/sneurona_assembly_renamed.fsa
  [Sneu_SN1]=$BASE/sn1/GCA_000875885.1.fasta.gz
  [Tgon_GCA_049996585]=$BASE/$TG
)

for a in "${!ASM[@]}"; do
  f=${ASM[$a]}
  echo "== $a $(date)"
  # the primary tract scan (also run in run_all.sh) for the control genome
  [ -s results/assembly/$a.ends.tsv ] || python3 $S/core/telo_assembly_scan.py "$f" results/assembly/$a --label $a
  bash   $M/01_self_alignment.sh       "$f" $a $R/01_self_alignment $T    > logs/m01_$a.log 2>&1
  bash   $M/02_trf_ends.sh             "$f" $a $R/02_trf             > logs/m02_$a.log 2>&1
  python3 $M/03_motif_scan_terminal500.py "$f" $a $R/03_motif500_$a.tsv > logs/m03_$a.log 2>&1
  bash   $M/04_kmer_enrichment.sh      "$f" $a $R/04_kmer $T         > logs/m04_$a.log 2>&1
  bash   $M/05_tidk_explore.sh         "$f" $a $R/05_tidk            > logs/m05_$a.log 2>&1
  bash   $M/06_quartet.sh              "$f" $a $R/06_quartet $T      > logs/m06_$a.log 2>&1
  bash   $M/09_nucmer_selfplot.sh      "$f" $a $R/09_nucmer $T       > logs/m09_$a.log 2>&1
  bash   $M/10_repeatmasker_simple.sh  "$f" $a $R/10_repeatmasker $T > logs/m10_$a.log 2>&1
done
pairs=(); for a in "${!ASM[@]}"; do pairs+=("$a=${ASM[$a]}"); done
bash $M/08_telomerase.sh $R/08_telomerase "${pairs[@]}" > logs/m08.log 2>&1
echo METHODS_ASSEMBLY_DONE

# 07: read screens not already done by run_all.sh
#  S. neurona SN3 Illumina (SRR30909101; 20 bp terminal window) and T. gondii ONT (SRR32985085, positive control)
export TELOSEARCHLR=$SNV/TeloSearchLR/TeloSearchLR.py
[ -s $R/07_reads/Sneu_SN3_SRR30909101_Illumina.summary.tsv ] || \
  bash $M/07_read_screens.sh $SNV/results/SRR30909101_raw.fasta Sneu_SN3_SRR30909101_Illumina $R/07_reads illumina $T > logs/m07_101.log 2>&1
if [ ! -s reads/SRR32985085.fastq ]; then
  (cd sra && prefetch --max-size 60G SRR32985085 -O . && fasterq-dump --threads 16 --outdir ../reads --temp tmp SRR32985085/SRR32985085.sra*) > logs/srr32985085.log 2>&1
fi
PATH=$SNV/TideHunter/bin:$BASE/venv/bin:$PATH \
  bash $M/07_read_screens.sh reads/SRR32985085.fastq Tgon_SRR32985085_ONT $R/07_reads longread $T > logs/m07_tg.log 2>&1
echo METHODS_ALL_DONE
