#Author: Rafeed Rahman Turjya
#Address: Kissinger Lab, UGA
#Upload Date: 08/24/2026
#Script Description: Annotate SN3 proteins with EnTAP
#Script Aim: Generate functional annotation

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

ml EnTAP/2.2.0-GCCcore-11.3.0

p="/path/to/FASTA_and_params_directory"
q="/path/to/Output_directory"

mkdir $q
cp $p/proteins.fasta $q/

EnTAP\
 --run\
 --run-ini $p/entap_run_RRT.params\
 --entap-ini $p/entap_config_RRT.ini\
 -t N

#Replace N with number of threads

ml purge
