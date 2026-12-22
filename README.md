# **GitHub repo for SN3v2 Genome Annotation**

Annotation files, scripts and figure code for the *Sarcocystis neurona* SN3_V2 genome paper [citation and DOI: to add when published].
- BioProject PRJNA1156086, BioSample SAMN44100068. GenBank assembly accession: [to add]
- 8,104 genes (6,602 protein-coding, 1,428 ncRNA, 71 tRNA, 3 rRNA) on 245 sequences (16 scaffolds, 229 contigs)

## Annotation Files
- SN3v2_curated.gff3 - final annotation (GFF3)
- SN3v2_proteins.faa - the 6,602 protein sequences
- SN3v2_genome.tbl - the same annotation as an NCBI feature table
- MD5SUMS - checksums of the files above
- Genome FASTA (SN3v2_genome.fsa) - not stored here: the file (123 MiB) is larger than GitHub's 100 MiB limit for a normal file [where to get it: release, Zenodo DOI or GenBank accession: to add]

Locus tags have the form `SN3V2_<s or c><NNN><GGGGGG>`: s = scaffold, c = contig, NNN = sequence number, GGGGGG = gene number along the sequence.
Earlier locus tags are not in these files; the old-to-new table is Supplementary Data File 2 of the paper.

## Functional Annotation
### Author: Rafeed Rahman Turjya
Bash Scripts:
- SN3_restrucannot_protein_annotate_DeepTMHMM_RRT.sh
- SN3_restrucannot_protein_annotate_EnTAP_RRT.sh
- SN3_restrucannot_protein_annotate_SignalP_RRT.sh
- entap_config_RRT.ini
- entap_run_RRT.params

Python Scripts
- Annotation_Call_RRT.py
- InterPro_Annotation_Combined_RRT.py
- Trim_SeqSearch_Description_RRT.py

R Scripts
- R_Commands_Functional_Annotation_RRT.R

## Repeat Analysis
### Author: Rafeed Rahman Turjya
Bash Scripts:
- Genome_Nucmer_RRT.sh
- Genome_RepeatMasker_RRT.sh

## Supplementary Material Scripts
### Author: Jamie K. Norris
R Scripts:
- supplementary_material_1.R - splice-site usage of the annotated introns (Supplementary Table 6)
- supplementary_material_3.R - naming of the sequences and genes, product names and the checks before the NCBI submission

Bash Scripts:
- supplementary_material_2.sh - intergenic distances

## Reproducing the Annotation, Tables and Figures
R Scripts (folder R):
- 01_final_annotation.R - final GFF3 and proteins from the annotation release of 9 December 2026 (gene extents, product names, locus-tag numbering, 28S rRNA, public GFF3)
- apply_products.R - product names (called by 01_final_annotation.R)
- 02_gff3_to_feature_table.R - GFF3 to NCBI feature table
- 03_check_proteins.R - every CDS re-translated and compared with the protein FASTA
- 04_gene_statistics.R - the annotation rows of Table 3
- 05_splice_sites.R - Supplementary Table 6
- 06_product_classes.R - product-name classes quoted in the Results
- 07_gffcompare_table.R - Supplementary Table 5
- 08_completeness_table.R - Supplementary Table 7
- 09_28S_extent.R - check of the 28S rRNA extent
- 10_table2asn.R - GenBank submission file
- 11_sequence_names.R - check of the sequence names
- 12_intergenic_distances.R - intergenic distances

Figure Scripts (folder figures):
- make_all_figures.R - Figures 1 to 3 and Supplementary Figures 1 to 4, 6 and 7
- suppfig9_mapping.R, suppfig9_coverage.R - Supplementary Figure 9

Input Tables (folder inputs): decision tables, the coordinate adjustments and the curators' product table.
Run order, inputs and the expected checksums and numbers are in [REPRODUCING.md](REPRODUCING.md).

## Assembly, De-hosting and Hi-C Scaffolding
### Author: Rodrigo de Paula Baptista
[to add]

## Telomere Analysis
### Author: Ankush Sharma
[to add]
