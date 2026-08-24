#Author: Rafeed Rahman Turjya
#Address: Kissinger Lab, UGA
#Upload Date: 08/24/2026
#Script Description: Annotate SN3 proteins with SignalP
#Script Aim: Generate Signal Peptide domain annotation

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

ml Python/3.10.4-GCCcore-11.3.0

p="/path/to/FASTA_directory"
q="/path/to/Output_directory"

. ~/pyenv/SignalP/bin/activate
#SignalP was installed in a python environment named "SignalP" prior to the run, which was then activated here

signalp6\
 --fastafile $p/proteins.fasta\
 --output_dir $q\
 --model_dir /path/to/SignalP/signalp6_slow_sequential/signalp-6-package/models/\
 --organism eukarya\
 --mode slow\
 -bs N\
 -wp N\
 -tt N\
 --format all

#Replace N with number of threads

ml purge
