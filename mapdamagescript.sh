#!/bin/bash

#SBATCH --array=1-6
#SBATCH --account=def-gagnoned
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=2-23:55:00
#SBATCH --mail-user=sstoltz@uoguelph.ca
#SBATCH --mail-type=END,FAIL

# ==========================================================
#  Assessing quality of alignment with bwa for a single sample (119_Leehom) to the reference genome of S chilense
#  using mapDamage.
#  Originally writted by Sophia Stoltz on Nov 4th, 2025.
# ==========================================================
#This is the original array code, array=1-11:2
# Load required modules
module load python
module load r
module load gsl
module load samtools/1.18
module load picard/3.1.0
module load bamtools/2.5.2

# Ensure my user-installed python packages are on PATH
#export PATH=$HOME/.local/bin:$PATH

# Run mapDamage2
#mapDamage \
#    -i 198_RG_MD_Leehom.bam \
#    -r S_chilense_reference.fasta \
#    --merge-reference-sequences \
    #--rescale
    #--no-stats    # remove this if I want R-based statistical estimation

#mapDamage \
#    -i 198_RG_MD_Leehom_rescaled.bam \
#    -r S_chilense_reference.fasta \
#    --merge-reference-sequences \
#    --rescale
    #--no-stats    # remove this if I want R-based statistical estimation

#Below is a job array for mapdamage2.
if [ $SLURM_ARRAY_TASK_ID -eq 1 ]; then
mapDamage -i bwa_out/193_Leehom_trim1bp.sorted.bam \
          -r S_chilense_Hirise.fasta \
          --merge-reference-sequences
mapDamage -i bwa_out/194_Leehom_trim1bp.sorted.bam \
          -r S_chilense_Hirise.fasta \
          --merge-reference-sequences
fi

if [ $SLURM_ARRAY_TASK_ID -eq 2 ]; then
mapDamage -i bwa_out/195_Leehom_trim1bp.sorted.bam \
          -r S_chilense_Hirise.fasta \
          --merge-reference-sequences
mapDamage -i bwa_out/196_Leehom_trim1bp.sorted.bam \
          -r S_chilense_Hirise.fasta \
          --merge-reference-sequences
fi


if [ $SLURM_ARRAY_TASK_ID -eq 3 ]; then
mapDamage -i bwa_out/198_Leehom_trim1bp.sorted.bam \
          -r S_chilense_Hirise.fasta \
          --merge-reference-sequences
mapDamage -i bwa_out/199_Leehom_trim1bp.sorted.bam \
          -r S_chilense_Hirise.fasta \
          --merge-reference-sequences
fi

if [ $SLURM_ARRAY_TASK_ID -eq 4 ]; then
mapDamage -i bwa_out/200_Leehom_trim1bp.sorted.bam \
          -r S_chilense_Hirise.fasta \
          --merge-reference-sequences
mapDamage -i bwa_out/201_Leehom_trim1bp.sorted.bam \
          -r S_chilense_Hirise.fasta \
          --merge-reference-sequences
fi

if [ $SLURM_ARRAY_TASK_ID -eq 5 ]; then
mapDamage -i bwa_out/202_Leehom_trim1bp.sorted.bam \
          -r S_chilense_Hirise.fasta \
          --merge-reference-sequences
mapDamage -i bwa_out/204_Leehom_trim1bp.sorted.bam \
          -r S_chilense_Hirise.fasta \
          --merge-reference-sequences
fi

if [ $SLURM_ARRAY_TASK_ID -eq 6 ]; then
mapDamage -i bwa_out/205_Leehom_trim1bp.sorted.bam \
          -r S_chilense_Hirise.fasta \
          --merge-reference-sequences
mapDamage -i bwa_out/206_Leehom_trim1bp.sorted.bam \
          -r S_chilense_Hirise.fasta \
          --merge-reference-sequences
fi
