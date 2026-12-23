#!/usr/bin/env bash
# 8. Telomerase reverse transcriptase (TERT) in each assembly.
#    The T. gondii ME49 TERT (TGME49_209650, UniProt S8FBR2) and coccidian orthologs
#    (Neospora caninum F0V869, Besnoitia besnoiti A0A2A9M8C1) are fetched from UniProt;
#    TgTERT is aligned to each assembly with miniprot (spliced protein-to-genome), the
#    best model is translated, and all proteins are aligned with MUSCLE 5.
# Usage: 08_telomerase.sh <outdir> <label=assembly.fa[.gz]> [label=assembly ...]
set -euo pipefail
OUT=$1; shift
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"
REF=$OUT/coccidian_TERT_uniprot.faa
if [ ! -s "$REF" ]; then
  for acc in S8FBR2 F0V869 A0A2A9M8C1; do
    curl -sf "https://rest.uniprot.org/uniprotkb/$acc.fasta"
  done > "$REF"
fi
seqkit grep -r -p S8FBR2 "$REF" > "$OUT/TgTERT.faa"
cp "$REF" "$OUT/TERT_all.faa"
echo -e "assembly\tcontig\tstart\tend\tstrand\tidentity\tpositive_frac\tquery_cov_aa\tframeshifts\tstop_codons\tmodel_aa" > "$OUT/TERT_hits.tsv"
for pair in "$@"; do
  LAB=${pair%%=*}; ASM=${pair#*=}
  miniprot -t 8 --trans --gff -I "$ASM" "$OUT/TgTERT.faa" > "$OUT/$LAB.TgTERT.miniprot.gff" 2> /dev/null || true
  python3 "$HERE/helpers/parse_miniprot.py" "$OUT/$LAB.TgTERT.miniprot.gff" "$LAB" "$OUT/TERT_all.faa" >> "$OUT/TERT_hits.tsv"
done
muscle -align "$OUT/TERT_all.faa" -output "$OUT/TERT_all.muscle.afa" > "$OUT/muscle.log" 2>&1 || \
muscle -in "$OUT/TERT_all.faa" -out "$OUT/TERT_all.muscle.afa" >> "$OUT/muscle.log" 2>&1
