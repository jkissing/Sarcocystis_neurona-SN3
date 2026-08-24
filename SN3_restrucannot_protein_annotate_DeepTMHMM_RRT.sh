#Author: Rafeed Rahman Turjya
#Address: Kissinger Lab, UGA
#Upload Date: 08/24/2026
#Script Description: Annotate SN3 proteins with DeepTMHMM
#Script Aim: Generate Transmembrane domain annotation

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

ml Python/3.9.6-GCCcore-11.2.0

m="/path/to/DeepTMHMM_directory"
p="/path/to/FASTA_directory"
q="/path/to/Output_directory"

. ~/pyenv/DeepTMHMM/bin/activate

cd $m
python3 predict.py\
 --fasta $p/proteins.fasta\
 --output-dir $q

ml purge
