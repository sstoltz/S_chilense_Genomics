#!/bin/bash
#SBATCH --account=def-gagnoned
#SBATCH --mem=128G
#SBATCH --cpus-per-task=32
#SBATCH --output=logs/log_rohan_stats_09_%J.out
#SBATCH --time=2-23:55 #DD-HH:MM
#SBATCH --mail-user=sstoltz@uoguelph.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load StdEnv/2023
module load gcc/12.3


sh rohan_stats_09-1.sh

#gzip *.vcf
