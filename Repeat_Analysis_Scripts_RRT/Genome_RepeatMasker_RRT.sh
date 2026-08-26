#Author: Rafeed Rahman Turjya
#Address: Kissinger Lab, UGA
#Upload Date: 08/25/2026
#Script Description: Find Repeats in Genome with RepeatMasker
#Script Aim: Find simple repeats and low-complexity regions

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

ml RepeatMasker/4.2.3-foss-2023a

p="/path/to/FASTA_directory"

RepeatMasker\
 -pa N\
 -noint\
 -species "eukaryota"\
 -xsmall\
 -dir $p/T_gondii_Output_Directory\
 $p/GCA_049996585.1_ASM4999658v1_genomic.fna

RepeatMasker\
 -pa N\
 -noint\
 -species "eukaryota"\
 -xsmall\
 -dir $p/S_neurona_Output_Directory\
 $p/SN3v2_Assembly.fsa

#-noint was used to avoid annotating interspersed Repeats
#Replace N with number of threads

ml purge
