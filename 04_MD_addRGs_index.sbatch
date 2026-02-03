#!/bin/bash
#SBATCH --account=def-gagnoned
#SBATCH --mem=120G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/log_MD_addRGs_index_01_%J.out
#SBATCH --time=1-23:55 #DD-HH:MM
#SBATCH --mail-user=sstoltz@uoguelph.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load StdEnv/2023
module load gcc/12.3
module load samtools/1.18
module load picard/3.1.0
module load bamtools/2.5.2


cores = 4
sh MD_addRGs_index_04.sh -c $cores
