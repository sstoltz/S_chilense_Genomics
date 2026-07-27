#!/bin/bash
#SBATCH --account=def-gagnoned
#SBATCH --mem=24G
#SBATCH --cpus-per-task=6
#SBATCH --output=logs/log_diversity_stats_06_%J.out
#SBATCH --time=0-02:55 #DD-HH:MM
#SBATCH --mail-user=sstoltz@uoguelph.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load StdEnv/2023
module load gcc/12.3
module load samtools/1.18
module load picard/3.1.0
module load bamtools/2.5.2
module load r

sh diversity_stats_06.sh
