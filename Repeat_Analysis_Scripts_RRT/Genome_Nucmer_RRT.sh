#Author: Rafeed Rahman Turjya
#Address: Kissinger Lab, UGA
#Upload Date: 08/25/2026
#Script Description: Dotplot analysis of Genomes
#Script Aim: Find repeat regions across the Genomes

#!/bin/bash
#SBATCH --job-name=	#Job name
#SBATCH --partition=	#Partition name
#SBATCH --ntasks=	#Task
#SBATCH --cpus-per-task=	#CPU core number
#SBATCH --mem=	#RAM
#SBATCH --time=	#Runtime
#SBATCH --output=	#Standard output log
#SBATCH --mail-user=	#Mail
#SBATCH --mail-type=	#Mail events (BEGIN, END, FAIL, ALL)

p="/path/to/FASTA_directory"

ml SeqKit/2.9.0

#seqkit seq was used to remove all sequences less than 100kb in size from GCA_049996585.1_ASM4999658v1_genomic.fna

seqkit seq\
 -m 100000\
 $p/GCA_049996585.1_ASM4999658v1_genomic.fna\
 -o $p/T_gondii_genome_minimum100k_seq.fsa

#seqkit grep was used to keep only the scaffolds from SN3v2_Assembly.fsa

seqkit grep\
 -r\
 -p scaffold\
 $p/SN3v2_Assembly.fsa\
 -o $p/SN3v2_Assembly_scaffold.fsa

ml purge

ml MUMmer/4.0.1-GCCcore-13.3.0

#l36c72
#-l will be set to 36
#-c will be set to 72
#Minimum length plotted will be 72bp
#--maxmatch will be set to identify all possible matches

nucmer\
 -l 36\
 -c 72\
 -p Tg_v_Tg_l36_c72\
 -t N\
 --maxmatch\
 --nosimplify\
 $p/T_gondii_genome_minimum100k_seq.fsa\
 $p/T_gondii_genome_minimum100k_seq.fsa

mummerplot\
 --large\
 -p Tg_v_Tg_l36_c72\
 $p/Tg_v_Tg_l36_c72.delta\
 --title Tg_v_Tg_l36_c72\
 -t png

nucmer\
 -l 36\
 -c 72\
 -p Sn_v_Sn_l36_c72\
 -t N\
 --maxmatch\
 --nosimplify\
 $p/SN3v2_Assembly_scaffold.fsa\
 $p/SN3v2_Assembly_scaffold.fsa

mummerplot\
 --large\
 -p Sn_v_Sn_l36_c72\
 $p/Sn_v_Sn_l36_c72.delta\
 --title Sn_v_Sn_l36_c72\
 -t png

#l36c100
#-l will be set to 36
#-c will be set to 100
#Minimum length plotted will be 100bp
#--maxmatch will be set to identify all possible matches

nucmer\
 -l 36\
 -c 100\
 -p Tg_v_Tg_l36_c100\
 -t N\
 --maxmatch\
 --nosimplify\
 $p/T_gondii_genome_minimum100k_seq.fsa\
 $p/T_gondii_genome_minimum100k_seq.fsa

mummerplot\
 --large\
 -p Tg_v_Tg_l36_c100\
 $p/Tg_v_Tg_l36_c100.delta\
 --title Tg_v_Tg_l36_c100\
 -t png

nucmer\
 -l 36\
 -c 100\
 -p Sn_v_Sn_l36_c100\
 -t N\
 --maxmatch\
 --nosimplify\
 $p/SN3v2_Assembly_scaffold.fsa\
 $p/SN3v2_Assembly_scaffold.fsa

mummerplot\
 --large\
 -p Sn_v_Sn_l36_c100\
 $p/Sn_v_Sn_l36_c100.delta\
 --title Sn_v_Sn_l36_c100\
 -t png

ml purge
