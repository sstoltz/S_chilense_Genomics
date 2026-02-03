#!/bin/bash
#SBATCH --account=def-gagnoned
#SBATCH --mem=12G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/log_alignstats_03_%J.out
#SBATCH --time=0-23:55 #DD-HH:MM
#SBATCH --mail-user=sstoltz@uoguelph.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load StdEnv/2023
module load gcc/12.3
module load samtools/1.18
module load picard/3.1.0
module load bamtools/2.5.2


cores=4 #make this equal to the cpus-per-task argument given to sbatch on line 4

sh alignstats_03.sh -c $cores
