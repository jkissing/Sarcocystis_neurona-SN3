# Telomere Analysis Scripts

Scripts for finding telomeres in the *S. neurona* SN3 v2 assembly and its raw reads. The same
screen is run on *S. neurona* SN1 (GCA_000875885.1), *S. calchasi* Giessen16 (PacBio HiFi,
GCA_964212155; Maier-Sam et al. 2025, *PLOS ONE* 20:e0322226) and *T. gondii*
(GCA_049996585.1) for comparison.

## Folders

```
core/          telo_assembly_scan.py   telomere-like tandem tracts in an assembly and their distance to contig ends
               telo_read_scan.py       raw-read screen: reads with >= 3 tandem copies of a motif, and whether the tract is at a read end
pipeline/      run_all.sh              downloads data, runs both core scans, maps telomeric reads back (minimap2), tidk, TeloSearchLR
method_panel/  01_self_alignment.sh    all-vs-all self-alignment (minimap2 -x ava-ont)
               02_trf_ends.sh          TRF on the terminal 5 kb, filtered to the terminal 500 bp
               03_motif_scan_terminal500.py   motif panel (TTAGGG, TTTAGGG, CCCTAA, TTGGTG, TGTGGG; <= 1 mismatch)
               04_kmer_enrichment.sh   k-mer (k = 21, 31) enrichment at contig ends, jellyfish + KMC
               05_tidk_explore.sh      tidk explore (k = 5-12, terminal 2 %) and tidk search
               06_quartet.sh           quarTeT TeloExplorer (-c other) and CentroMiner
               07_read_screens.sh      raw-read motif scan + TeloSearchLR/TideHunter (long reads and Illumina)
               08_telomerase.sh        TERT search: T. gondii TGME49_209650 -> miniprot -> MUSCLE
               09_nucmer_selfplot.sh   nucmer self-alignment dot plots (sequences >= 100 kb)
               10_repeatmasker_simple.sh   RepeatMasker -noint (simple / low-complexity repeats)
               run_methods.sh          runs 01-10 on all assemblies
               summarise_methods.R     collects the outputs into tables (TSV + Excel) and a figure
               helpers/                small parsers used by the scripts above
report/        telomere_report.Rmd     R Markdown report: tables, figures (PDF/PNG/TIFF), Excel workbook
```

## Running

```bash
BASE=/path/to/workdir SNV=/path/to/sn3_data bash pipeline/run_all.sh
BASE=/path/to/workdir SNV=/path/to/sn3_data bash method_panel/run_methods.sh
Rscript method_panel/summarise_methods.R $BASE/results/methods methods_summary
```

`BASE` is the working folder for downloads and results. `SNV` holds the SN3 v2 assembly
(`sneurona_assembly_renamed.fsa`), its reads, TeloSearchLR and TideHunter.

**Software:** Python 3, R (data.table, ggplot2, patchwork, openxlsx, rmarkdown), sra-tools,
minimap2, seqkit, tidk, TideHunter, TeloSearchLR, TRF, jellyfish, KMC, quarTeT (Python ≥ 3.12,
from GitHub), RepeatMasker, miniprot, MUMmer 4 and MUSCLE 5.

### Author: Ankush Sharma
