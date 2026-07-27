#!/bin/bash
#SBATCH --account=def-gagnoned
#SBATCH --mem=24G
#SBATCH --cpus-per-task=6
#SBATCH --output=logs/log_betascan_stats_08_%J.out
#SBATCH --time=0-2:55 #DD-HH:MM
#SBATCH --mail-user=sstoltz@uoguelph.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load StdEnv/2023
module load gcc/12.3
module load python/3.10

pip install --no-index --upgrade pip
pip install sympy --no-index
pip install numpy --no-index

sh betascan_stats_08.sh

#gzip *.vcf
