# Telomere Analysis Scripts

Telomere screen of the *S. neurona* SN3 v2 assembly and raw reads, with *S. neurona* SN1,
*S. calchasi* Giessen16 and *T. gondii* as comparison genomes.

- `core/`: assembly scan (`telo_assembly_scan.py`) and raw-read scan (`telo_read_scan.py`) for telomeric repeats
- `pipeline/run_all.sh`: downloads data and runs the core scans, read mapping, tidk and TeloSearchLR
- `method_panel/`: telomere-determination methods 01–10 (self-alignment, TRF, motif scan, k-mer enrichment, tidk, quarTeT, read screens, telomerase search, nucmer, RepeatMasker); `run_methods.sh` runs them all and `summarise_methods.R` makes the tables

```bash
BASE=/path/to/workdir SNV=/path/to/sn3_data bash pipeline/run_all.sh
BASE=/path/to/workdir SNV=/path/to/sn3_data bash method_panel/run_methods.sh
```

### Author: Ankush Sharma
