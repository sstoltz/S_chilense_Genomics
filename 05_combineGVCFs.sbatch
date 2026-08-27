#!/bin/bash
#SBATCH --account=def-gagnoned
#SBATCH --mem=40G
#SBATCH --cpus-per-task=16
#SBATCH --output=logs/log_combine_VCFs_05_%J.out
#SBATCH --time=0-05:55 #DD-HH:MM
#SBATCH --mail-user=sstoltz@uoguelph.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load StdEnv/2023
module load gcc/12.3
module load samtools/1.18
module load picard/3.1.0
module load bamtools/2.5.2
module load gatk/4.4.0.0
module load r/4.5.0

sh combineGVCFs_05-1.sh
sh LDprune-PopStructure-Demography_05-2.sh
