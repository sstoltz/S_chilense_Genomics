#!/bin/bash

#SBATCH --account=def-gagnoned
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=2-23:55:00
#SBATCH --mail-user=sstoltz@uoguelph.ca
#SBATCH --mail-type=START,END,FAIL
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Load modules
module load StdEnv/2020
module load bamutil
module load samtools

#This script was written to clip 1bp from each herbarium sample .bam file because technical artifacts (?) noticed duirng aDNA validation were present.
#Typical depurination and deamination patterns were not found in initial runs with mapdamage2 and were flawed by a drop in expected frequencies at each read terminus.
#Therefore, with no biological explanation for this, we clipped 1bp from the 3' and 5' end of all reads in herbarium samples. 

cd bwa_out
# Loop over all Leehom BAM files
for bam in *_Leehom.bam
do
    # Remove .bam extension
    sample=$(basename "$bam" .bam)

    echo "Trimming $bam ..."

    # Trim 1 bp from both ends
    bam trimBam \
        "$bam" \
        "${sample}_trim1bp.bam" \
        -L 1 \
        -R 1 \
        -c

    # Fix mate information (requires name-sorted BAM, not coordinate sorted, so we have to do extra indexing/sorting...)
    samtools sort -n "${sample}_trim1bp.bam" -o "${sample}_name.bam"
    samtools fixmate -m "${sample}_name.bam" "${sample}_fixmate.bam"

    # Coordinate sort and index
    samtools sort "${sample}_fixmate.bam" -o "${sample}_trim1bp.sorted.bam"
    samtools index "${sample}_trim1bp.sorted.bam"

    #Cleanup intermediate bam files
    rm "${sample}_name.bam" "${sample}_fixmate.bam" "${sample}_trim1bp.bam"

    echo "Finished $bam"
done

echo "All BAM files processed."
