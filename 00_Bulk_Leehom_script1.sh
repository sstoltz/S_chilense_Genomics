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

#The following script is for cleaning reads with the program leeHom, on ancient DNA settings, originally written by - Edeline Gagnon- 26 Mars 2024

#Load relevant modules
module load apptainer/1.3.5

#running this from the correct folder - in my case, /scratch/sstoltz/fastqfiles/herbarium_collection/.
#cd ./herbarium_collection/

#LeeHom script
apptainer exec --bind /scratch:/scratch \
/scratch/sstoltz/grenaud-tools.sif \
leeHom --ancientdna --auto -t 3 \
-fq1 119_R1.fq.gz -fq2 119_R2.fq.gz \
-fqo 119_Leehom 

#apptainer exec --bind /scratch:/scratch \
#/scratch/sstoltz/fastqfiles/herbarium_collection/grenaud-tools.sif \
#leeHom --ancientdna --auto -t 3 \
#-fq1 120_R1.fq.gz -fq2 120_R2.fq.gz \
#-fqo /scratch/sstoltz/fastqfiles/herbarium_collection/leehom/120_Leehom &

#apptainer exec --bind /scratch:/scratch \
#/scratch/sstoltz/fastqfiles/herbarium_collection/grenaud-tools.sif \
#leeHom --ancientdna --auto -t 3 \
#-fq1 121_R1.fq.gz -fq2 121_R2.fq.gz \
#-fqo /scratch/sstoltz/fastqfiles/herbarium_collection/leehom/121_Leehom &

#apptainer exec --bind /scratch:/scratch \
#/scratch/sstoltz/fastqfiles/herbarium_collection/grenaud-tools.sif \
#leeHom --ancientdna --auto -t 3 \
#-fq1 129_R1.fq.gz -fq2 129_R2.fq.gz \
#-fqo /scratch/sstoltz/fastqfiles/herbarium_collection/leehom/129_Leehom &

#apptainer exec --bind /scratch:/scratch \
#/scratch/sstoltz/fastqfiles/herbarium_collection/grenaud-tools.sif \
#leeHom --ancientdna --auto -t 3 \
#-fq1 191_R1.fq.gz -fq2 191_R2.fq.gz \
#-fqo /scratch/sstoltz/fastqfiles/herbarium_collection/leehom/191_Leehom &

#apptainer exec --bind /scratch:/scratch \
#/scratch/sstoltz/fastqfiles/herbarium_collection/grenaud-tools.sif \
#leeHom --ancientdna --auto -t 3 \
#-fq1 192_R1.fq.gz -fq2 192_R2.fq.gz \
#-fqo /scratch/sstoltz/fastqfiles/herbarium_collection/leehom/192_Leehom &

#apptainer exec --bind /scratch:/scratch \
#/scratch/sstoltz/fastqfiles/herbarium_collection/grenaud-tools.sif \
#leeHom --ancientdna --auto -t 3 \
#-fq1 193_R1.fq.gz -fq2 193_R2.fq.gz \
#-fqo /scratch/sstoltz/fastqfiles/herbarium_collection/leehom/193_Leehom &

#apptainer exec --bind /scratch:/scratch \
#/scratch/sstoltz/fastqfiles/herbarium_collection/grenaud-tools.sif \
#leeHom --ancientdna --auto -t 3 \
#-fq1 194_R1.fq.gz -fq2 194_R2.fq.gz \
#-fqo /scratch/sstoltz/fastqfiles/herbarium_collection/leehom/194_Leehom &

#apptainer exec --bind /scratch:/scratch \
#/scratch/sstoltz/fastqfiles/herbarium_collection/grenaud-tools.sif \
#leeHom --ancientdna --auto -t 3 \
#-fq1 195_R1.fq.gz -fq2 195_R2.fq.gz \
#-fqo /scratch/sstoltz/fastqfiles/herbarium_collection/leehom/195_Leehom &

#apptainer exec --bind /scratch:/scratch \
#/scratch/sstoltz/fastqfiles/herbarium_collection/grenaud-tools.sif \
#leeHom --ancientdna --auto -t 3 \
#-fq1 196_R1.fq.gz -fq2 196_R2.fq.gz \
#-fqo /scratch/sstoltz/fastqfiles/herbarium_collection/leehom/196_Leehom &

wait
echo "All Leehom scripts have completed."

