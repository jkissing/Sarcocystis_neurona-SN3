#!/usr/bin/env bash
# 10. RepeatMasker simple repeats and low-complexity sequence only (-noint),
#     then the share of each contig's terminal 10 kb vs interior that is masked,
#     and the simple-repeat units found within the terminal 1 kb.
# Usage: 10_repeatmasker_simple.sh <assembly.fa[.gz]> <label> <outdir> [threads]
set -euo pipefail
ASM=$1; LAB=$2; OUT=$(realpath -m "$3"); T=${4:-16}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT/$LAB"
FA=$OUT/$LAB/$LAB.fa
zcat -f "$ASM" | sed 's/^>ENA|[^|]*|\([^ ]*\).*/>\1/' > "$FA"
RepeatMasker -noint -pa "$T" -xsmall -dir "$OUT/$LAB" "$FA" > "$OUT/$LAB/rm.log" 2>&1
python3 "$HERE/helpers/summarise_repeatmasker.py" "$FA.out" "$FA" "$LAB" > "$OUT/$LAB.rm_simple_summary.tsv"
rm -f "$FA" "$FA.masked"
