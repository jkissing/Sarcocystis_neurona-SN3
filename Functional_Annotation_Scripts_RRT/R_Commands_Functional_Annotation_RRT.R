#Author: Rafeed Rahman Turjya
#Address: Kissinger Lab, UGA
#Upload Date: 08/24/2026
#Script Description: R commands for functional annotation merge
#Script Aim: Generate single tsv file that combines all functional annotations generated from different analyses
#Note: All of these tables as well as the output are available in Supplementary File 1

##EnTAP

all_EnTap_output=read.delim("/path/to/entap_results.tsv")

###Selecting following columns and trimming the EnTap output
####Query_Sequence
####SeqSearch_Description, 
####Database_EggNOG_Description
####Database_EggNOG_KEGG_KO
####Database_EggNOG_Protein_Domains
####Database_EggNOG_Member_OGs

Min_EnTap_output = all_EnTap_output[,c(1,13,33,37,46,32)]
colnames(Min_EnTap_output)[1] <- c("Protein_ID")

#Write the trimmed output to a TSV file so that python script can be run

write.table(Min_EnTap_output,file="/path/to/entap_results_trimmed.tsv",sep="\t",row.names = F,col.names=T)

###Run Trim_SeqSearch_Description_RRT.py on this file and generate the SeqSearch_Description_Trimmed column

##EnTAP_Trimmed_Extended
###Loading the file with SeqSearch_Description_Trimmed column

Ext_Min_EnTap_output=read.delim("/path/to/entap_results_trimmed_extended.tsv")

##OrthoMCL
###Selecting following columns
###Query sequence id
###OrthoMCL group id

Ortho_noSn=read.delim("/path/to/SN3_curated_Proteome_OrthoMCL_noSN.tsv", header=T)
Ortho_Min = Ortho_noSn[,c(1,3)]
colnames(Ortho_Min) <- c("Protein_ID","OrthoMCL_Orthogroup")

##DeepTMHMM
###Prediction results generated from the headers of the "predicted_topologies.3line" output file using SeqKit (seqkit seq -n) and sed

DeepTMHMM_output=read.delim("/path/to/DeepTMHMM_Prediction_Results.tsv", header=T)
colnames(DeepTMHMM_output) <- c("Protein_ID","DeepTMHMM_Prediction")

##SignalP
###Selecting following columns
####ID
####Pred

SignalP_output=read.delim("/path/to/SignalP_Prediction_Results.tsv", header=T)
SignalP_Min = SignalP_output[,c(1,2)]
colnames(SignalP_Min) <- c("Protein_ID","SignalP_Prediction")

##InterPro
###InterPro results were manually filtered first on excel by only keeping hits with E-value less than 10E-5 that come from Pfam, SUPERFAMILY, PANTHER, or CATH-Gene3D
###Then InterPro_Annotation_Combined_RRT.py was run on this file to generate single annotation calls for each protein
###This file was loaded

InterPro_Consolidated=read.delim("/path/to/SN3_Curated_InterProScan_Single_Annotation.tsv", header=T)
colnames(InterPro_Consolidated)[1] <- c("Protein_ID")

##Protein_locus
###Location of each protein along with annotated SN3e1 proteins that overlap on each locus

Protein_locus=read.delim("/path/to/SN3v2_Protein_locus_with_SN3v1_LiftOff.tsv", header=T)
colnames(Protein_locus)[1] <- c("Protein_ID")

##Merge
output_list <- list(Protein_locus,Ext_Min_EnTap_output,Ortho_Min,DeepTMHMM_output,SignalP_Min,InterPro_Consolidated)
Merged_Results = Reduce(function(x, y) merge(x, y, by = "Protein_ID", all=T), output_list)

#Write
write.table(Merged_Results,file="/path/to/SN3_Curated_Merged_Annotation.tsv",sep="\t",row.names = F,col.names=T)

###Manual calls were added in a new column for the final annotation
