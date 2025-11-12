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

#bwa index -a is S_chilense_Hirise.fasta #only index the genome once :)
#bwa index -a bwtsw S_chilense_Hirise.fasta #Used bwtsw to index because genome was too big for "is" setting.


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
