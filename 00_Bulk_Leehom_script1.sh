#!/bin/bash
#SBATCH --account=def-gagnoned
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=8G
#SBATCH --time=0-23:55:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --mail-user=sstoltz@uoguelph.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

#The following script is for cleaning reads with the program leeHom, on ancient DNA settings, originally written by - Edeline Gagnon- 26th of March 2024, modified by Sophia Stoltz in October 2025.

#Load relevant modules
module load apptainer/1.3.5

#running this from the correct folder - in my case, /scratch/sstoltz/fastqfiles/herbarium_collection/.
cd ./herbarium_collection/

# Run LeeHom on all paired FASTQ files in the directory
for R1 in *_R1.fq.gz; do

    # Skip if no files match
    [[ -e "$R1" ]] || continue

    # Get sample name (everything before _R1.fq.gz)
    SAMPLE=${R1%_R1.fq.gz}
    R2="${SAMPLE}_R2.fq.gz"

    # Check that the matching R2 exists
    if [[ ! -f "$R2" ]]; then
        echo "Warning: Missing $R2. Skipping $SAMPLE."
        continue
    fi

    echo "Processing $SAMPLE..."

    apptainer exec --bind /scratch:/scratch \
        /scratch/sstoltz/grenaud-tools.sif \
        leeHom --ancientdna --auto -t 3 \
        -fq1 "$R1" \
        -fq2 "$R2" \
        -fqo "${SAMPLE}_LeeHom"

done

echo "All LeeHom jobs have completed."

# Below are some old Leehom commands I used which don't use a loop. These can be useful if you only want to do a couple samples and they each take 3 threads to run:

#apptainer exec --bind /scratch:/scratch \
#/scratch/sstoltz/grenaud-tools.sif \
#leeHom --ancientdna --auto -t 3 \
#-fq1 119_R1.fq.gz -fq2 119_R2.fq.gz \
#-fqo 119_Leehom 

#apptainer exec --bind /scratch:/scratch \
#/scratch/sstoltz/fastqfiles/herbarium_collection/grenaud-tools.sif \
#leeHom --ancientdna --auto -t 3 \
#-fq1 120_R1.fq.gz -fq2 120_R2.fq.gz \
#-fqo /scratch/sstoltz/fastqfiles/herbarium_collection/leehom/120_Leehom &

#wait
#echo "All Leehom scripts have completed."

