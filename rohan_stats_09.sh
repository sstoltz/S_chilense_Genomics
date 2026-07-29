module load bcftools
module load vcftools

#For this analysis I use rohan.
#The purpose is to seek to explain why heterozygosity is declining over time. Is it due to inbreeding, or demography?
#I will run rohan on all southern coastal samples, then for each temporal group of samples of southern coastal S. chilense. 

#My first step is to calculate the TS/TV ratio globally which is needed as input for rohan. Note - do not use linkage-pruned file for this.
vcftools --gzvcf SChilense.genotyped.SNP.Clean.12chrom.biallelic.noToco.vcf.gz --TsTv-summary
#Ts/TV ratio is 5045881/4048463 = 1.2464

#Rohan uses .bam files, not vcfs.
#For herbarium samples, the suffix is *_RG_MD_Leehom_trim1bp.bam in sstoltz/herbarium_collection/leehom/bwa_out/
#For field samples, the suffix is *_RG_MD.bam in sstoltz/field_collection/bwa_out/
#rohan will be run on each sample independently and then I can organize the data across groups if needed.

#Create a file of the names of all chromosomes/autosomes.
head -12 S_chilense_Hirise.fasta.fai | cut -f1 > autosomes.txt
#check that this worked
#cat autosomes.txt
# It worked :)

# So, then I will start with the modern field samples. 
#rohan --rohmu 2e-5 -o [output prefix] [reference genome] [BAM file]
#mkdir -p rohan_fieldsamples
#./rohan/bin/rohan \
#        --tstv 1.2464 \
#        --auto autosomes.txt \
#        --rohmu 2e-5 \
#        -o rohan_fieldsamples/64_321-01.rohan \
#        S_chilense_Hirise.fasta \
#        /project/def-gagnoned/sstoltz/field_collection/bwa_out/64_321-01_RG_MD.bam

#Add --hmm to the code to only run the decoding.

for bam in /project/def-gagnoned/sstoltz/field_collection/bwa_out/*_RG_MD.bam; do
    sample=$(basename "$bam" .bam)
    ./rohan/bin/rohan \
        -t 32 \
        --tstv 1.2464 \
        --auto autosomes.txt \
        --rohmu 5e-5 \
        -o rohan_fieldsamples/${sample} \
        S_chilense_Hirise.fasta \
        "$bam"
done

mkdir -p rohan_herbariumsamples
profiles=/home/sstoltz/projects/def-gagnoned/sstoltz/herbarium_collection/leehom/bwa_out/profilesDir
for bam in /project/def-gagnoned/sstoltz/herbarium_collection/leehom/bwa_out/*_RG_MD_Leehom_trim1bp.bam; do
    sample=$(basename "$bam" _Leehom_trim1bp.bam)
    deam5p=$(find "$profiles" -name "${sample}_MA_Leehom_classic_*_5p.prof")
    deam3p=$(find "$profiles" -name "${sample}_MA_Leehom_classic_*_3p.prof")
    ./rohan/bin/rohan \
        -t 32 \
        --tstv 1.2464 \
        --auto autosomes.txt \
        --rohmu 5e-5 \
        --deam5p "$deam5p" \
        --deam3p "$deam3p" \
        -o rohan_herbariumsamples/${sample} \
        S_chilense_Hirise.fasta \
        "$bam"
done

#This code below is what I ran when my rohan script didn't finish in 3 days, so I ran it in 4 parallel tasks. 
#It can also be modified to do all samples, I just didn't have a need for this.
# Number of Rohan jobs to run simultaneously
#NCPU=4

# Directories
#profiles=/home/sstoltz/projects/def-gagnoned/sstoltz/herbarium_collection/leehom/bwa_out/profilesDir
#bamdir=/home/sstoltz/projects/def-gagnoned/sstoltz/herbarium_collection/leehom/bwa_out
#outdir=rohan_herbariumsamples

#mkdir -p "$outdir"

# Samples to run
#samples="29_RG_MD
#31_RG_MD
#32_RG_MD
#33_RG_MD
#67_RG_MD
#70_RG_MD
#71_RG_MD
#72_RG_MD
#73_RG_MD
#75_RG_MD
#76_RG_MD
#77_RG_MD
#78_RG_MD
#80_RG_MD
#81_RG_MD
#83_RG_MD
#84_RG_MD
#85_RG_MD
#87_RG_MD
#88_RG_MD
#89_RG_MD
#90_RG_MD
#91_RG_MD
#92_RG_MD
#93_RG_MD
#94_RG_MD
#95_RG_MD"

#run_rohan () {
#
#    sample=$1
#    echo "Starting Rohan for sample ${sample} at $(date)"
#    bam=${bamdir}/${sample}_Leehom_trim1bp.bam
#    deam5p=$(find "$profiles" -name "${sample}_MA_Leehom_classic_*_5p.prof")
#    deam3p=$(find "$profiles" -name "${sample}_MA_Leehom_classic_*_3p.prof")
#    ./rohan/bin/rohan \
#        -t 8 \
#        --tstv 1.2464 \
#        --auto autosomes.txt \
#        --rohmu 5e-5 \
#        --deam5p "$deam5p" \
#        --deam3p "$deam3p" \
#        -o ${outdir}/${sample} \
#        S_chilense_Hirise.fasta \
#        "$bam"
#
#    echo "Finished Rohan for sample ${sample} at $(date)"
#}

#export -f run_rohan
#export profiles bamdir outdir

#echo "$samples" | parallel -j $NCPU run_rohan {}
