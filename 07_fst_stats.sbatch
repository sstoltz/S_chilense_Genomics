#!/bin/bash
#SBATCH --account=def-gagnoned
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/log_fst_stats_07_%J.out
#SBATCH --time=0-02:55 #DD-HH:MM
#SBATCH --mail-user=sstoltz@uoguelph.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load StdEnv/2023
module load gcc/12.3
module load samtools/1.18
module load bamtools/2.5.2
module load r

sh fst_stats_07.sh
