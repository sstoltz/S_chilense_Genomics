#!/bin/sh
#SBATCH --account=def-gagnoned
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=0-23:55:00
#SBATCH --mail-user=sstoltz@uoguelph.ca
#SBATCH --mail-type=BEGIN,END,FAIL

# ==========================================================
#  Assessing damage profile of all samples post-alignment to the reference genome of S chilense
#  using G. Renaud's bam2prof program.
#  Originally written by Sophia Stoltz on Dec 7th, 2025.
# ==========================================================

# Load required modules
module load r
module load samtools/1.18
module load python/3.11
pip install --user pandas matplotlib numpy

# Directory for output
OUTDIR="damage_profile_renaud"
mkdir -p "$OUTDIR"

# Path to bam2prof executable and to plot-making python function:
BAM2PROF="/home/sstoltz/projects/def-gagnoned/sstoltz/herbarium_collection/bam2prof/src/bam2prof" # adjust if needed
PYSCRIPT="/home/sstoltz/projects/def-gagnoned/sstoltz/herbarium_collection/bam2prof/src/plot_bam2prof.py"

# Loop over BAM files
for file in bwa_out/*_RG_MD_Leehom.bam; do
        base=$(basename "$file" _RG_MD_Leehom.bam) # remove suffix
        # Output profile files
        profile_5p="$OUTDIR/damageprofile_${base}_5p.prof"
        profile_3p="$OUTDIR/damageprofile_${base}_3p.prof"

        # Run bam2prof in classic mode
        "$BAM2PROF" -classic -minq 30 -minl 35 -length 10 \
        -5p "$profile_5p" \
        -3p "$profile_3p" \
        "$file" > "$OUTDIR/damageprofile_${base}.out"

# Generate histograms using the Python script in the src directory.
# Arguments: 5p file, 3p file, output prefix

        #python "$PYSCRIPT" "$profile_5p" "$profile_3p" "$OUTDIR/damageprofile_${base}"
done
