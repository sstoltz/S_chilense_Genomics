#!/bin/bash

#SBATCH --account=def-gagnoned
#SBATCH --cpus-per-task=28
#SBATCH --mem=120G
#SBATCH --time=6-23:55:00
#SBATCH --mail-user=sstoltz@uoguelph.ca
#SBATCH --mail-type=END,FAIL
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# ==========================================================
#  Aligning LeeHom-cleaned reads for a single sample (70_Leehom) to the reference genome of S chilense
#  using bwa aln/samse/sampe, then merge with samtools.
#  Originally writted by Sophia Stoltz on Oct 14, 2025.
# ==========================================================

module load bwa/0.7.17
module load samtools/1.18

#only index the genome once, then comment out the line :)
#bwa index -a is S_chilense_Hirise.fasta #This line doesn't work with Hirise genome, maybe because its too large? Use bwtsw command below. 
bwa index -a bwtsw S_chilense_Hirise.fasta #Used bwtsw to index because genome was too big for "is" setting.

#In this script, i replicated it many times to run different samples at once. You can use an array instead, but I didn't do that here. 

# --- Define paths ---
REF="/home/sstoltz/projects/def-gagnoned/sstoltz/herbarium_collection/leehom/S_chilense_Hirise.fasta"
WORKDIR="/home/sstoltz/projects/def-gagnoned/sstoltz/herbarium_collection/leehom"
OUTDIR="/home/sstoltz/projects/def-gagnoned/sstoltz/herbarium_collection/leehom/bwa_out"
SAMP="70_Leehom"

mkdir -p "$OUTDIR" logs
cd "$WORKDIR" || exit 1

# --- Run single-end + paired-end alignment and merge ---
echo "Starting alignment for ${SAMP} at $(date)"

samtools merge -o "${OUTDIR}/${SAMP}.bam" \
  <( nice -n 19 bwa samse "$REF" \
        <( nice -n 19 bwa aln -n 0.01 -o 2 -l 16500 -t 28 "$REF" "${SAMP}.fq.gz" ) \
        "${SAMP}.fq.gz" | samtools sort -@ 8 - ) \
  <( nice -n 19 bwa sampe "$REF" \
        <( nice -n 19 bwa aln -n 0.01 -o 2 -l 16500 -t 16 "$REF" "${SAMP}_r1.fq.gz" ) \
        <( nice -n 19 bwa aln -n 0.01 -o 2 -l 16500 -t 16 "$REF" "${SAMP}_r2.fq.gz" ) \
        "${SAMP}_r1.fq.gz" "${SAMP}_r2.fq.gz" | samtools sort -@ 8 - )


# --- Index BAM file ---
samtools index "${OUTDIR}/${SAMP}.bam"

echo "Finished alignment for ${SAMP} at $(date)"


#For field samples I used a different bwa command because I didnt have all the Leehom output files to merge, like for the herbarium samples:
#REF="/home/sstoltz/projects/def-gagnoned/sstoltz/field_collection/S_chilense_Hirise.fasta"
#WORKDIR="/home/sstoltz/projects/def-gagnoned/sstoltz/field_collection"
#OUTDIR="/home/sstoltz/projects/def-gagnoned/sstoltz/field_collection/bwa_out"
#SAMP="64_321-01"

#mkdir -p "$OUTDIR" logs
#cd "$WORKDIR" || exit 1

# --- Run only paired-end alignment because these field samples don't need to be run through Leehom ---
#echo "Starting alignment for ${SAMP} at $(date)"

#samtools sort -@ 8 \
#  <( nice -n 19 bwa sampe "$REF" \
#        <( nice -n 19 bwa aln -n 0.01 -o 2 -l 16500 -t 16 "$REF" "${SAMP}_R1.fq.gz" ) \
#        <( nice -n 19 bwa aln -n 0.01 -o 2 -l 16500 -t 16 "$REF" "${SAMP}_R2.fq.gz" ) \
#        "${SAMP}_R1.fq.gz" "${SAMP}_R2.fq.gz" ) \
#  -o "${OUTDIR}/${SAMP}.bam"

# --- Index BAM file ---
#samtools index "${OUTDIR}/${SAMP}.bam"
