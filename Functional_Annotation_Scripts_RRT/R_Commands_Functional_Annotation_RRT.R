#Author: Rafeed Rahman Turjya
#Address: Kissinger Lab, UGA
#Upload Date: 08/24/2026
#Script Description: R commands for functional annotation merge
#Script Aim: Generate single tsv file that combines all functional annotations generated from different analyses
#Note: All of these tables as well as the output are available in Supplementary File 1

##EnTAP

all_EnTap_output=read.delim("path/to/entap_results.tsv")
Min_EnTap_output = all_EnTap_output[,c(1,13,34,38,47,33)]

##OrthoMCL

Ortho_noSn=read.delim("path/to/OrthoMCL_results.tsv", header=F)
Ortho_Min = Ortho_noSn[,c(1,3)]
colnames(Ortho_Min) <- c("Query_Sequence","OrthoMCL_Orthogroup")

##DeepTMHMM
DeepTMHMM_output=read.delim("/path/to/DeepTMHMM_prediction.tsv", header=F)
colnames(DeepTMHMM_output) <- c("Query_Sequence","DeepTMHMM_Prediction")

##SignalP
SignalP_output=read.delim("/path/to/SignalP_prediction.tsv")
SignalP_Min = SignalP_output[,c(1,3)]
colnames(SignalP_Min) <- c("Query_Sequence","SignalP_Prediction")

##InterPro
InterPro_Combined=read.delim("/path/to/SN3_InterPro_singlecall.tsv")
colnames(InterPro_Combined)[1] <- c("Query_Sequence")

##Merge
output_list <- list(Min_EnTap_output,Ortho_Min,DeepTMHMM_output,SignalP_Min,InterPro_Combined)
Annotation_Merge = Reduce(function(x, y) merge(x, y, by = "Query_Sequence", all=T), output_list)

#Write
write.table(Annotation_Merge,file="/path/to/SN3_Annotation_Merged.tsv",sep="\t",row.names = F,col.names=T)
