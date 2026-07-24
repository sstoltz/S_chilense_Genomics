#!/bin/bash

samtools faidx S_chilense_Hirise.fasta

index reference genome so that it's ready for GATK - we need a .dict file.
java -jar $EBROOTPICARD/picard.jar CreateSequenceDictionary \
  R=S_chilense_Hirise.fasta \
  O=S_chilense_Hirise.dict

module load bcftools
module load gatk
module load vcftools
module load admixture

#After calling variants on individual bams with GATK HaplotypeCaller, I combine GVCFs across all samples.
#All the GVCFs are within the same folder and their paths are listed within Chilense.g.vcf.list. Made for much cleaner code.

#Run CombineGVCFs
gatk --java-options "-Xmx240G" CombineGVCFs \
  -R S_chilense_Hirise.fasta \
  -V Chilense.g.vcf.list \
  -O SChilense.g.vcf

#echo "Finished combineGVCFs at $(date)"

#Run GenotypeGVCF
#Here, notice I specified "--max-alternate-alleles 3" -  this is technically redundant because I filter for biallelic snps later. 

gatk --java-options "-Xmx240G" GenotypeGVCFs \
   -R S_chilense_Hirise.fasta \
   --verbosity ERROR \
   -V SChilense.g.vcf \
   --max-alternate-alleles 3 \
   -O SChilense.genotypedGVC.vcf

echo "Finished GenotypeeGVCFs at $(date)"

# SelectVariants. INDELs and SNPs
gatk SelectVariants \
   -R S_chilense_Hirise.fasta \
   -V SChilense.genotypedGVC.vcf \
   --select-type-to-include INDEL \
   --select-type-to-include SNP \
   -O SChilense.genotyped.SNP.and.INDEL.vcf

echo "Finished Selectvariants INDELs and SNPs at $(date)"

# Keep only Biallelic SNPs
gatk SelectVariants \
    -R S_chilense_Hirise.fasta \
    -V SChilense.genotyped.SNP.and.INDEL.vcf \
    --restrict-alleles-to BIALLELIC \
    -O SChilense.genotyped.BIALLELIC.SNP.and.INDEL.vcf

echo "Finished SelectVariants for biallelic SNPs at $(date)"

# Remove SNPs within 5 bp of an indel

bcftools filter -g 5 SChilense.genotyped.BIALLELIC.SNP.and.INDEL.vcf > SChilense.genotyped.BIALLELIC.SNP.and.INDEL.5bp.vcf

gatk --java-options "-Xmx240G" VariantFiltration \
     -R S_chilense_Hirise.fasta \
     -V SChilense.genotyped.BIALLELIC.SNP.and.INDEL.5bp.vcf \
     --filter-name "nSamples" \
     --filter-expression "AN < 5" \
     --filter-name "QDFilter" \
     --filter-expression "QD < 2.0" \
     --filter-name "MQ" \
     --filter-expression "MQ < 40.0" \
     --filter-name "QUAL30" \
     --filter-expression "QUAL < 30.0" \
     --filter-name "SOR" \
     --filter-expression "SOR > 3.0" \
     --filter-name "FS" \
     --filter-expression "FS > 60.0" \
     --filter-name "Low_depth3" \
     --filter-expression "DP < 3" \
     --filter-name "ReadPosRankSum_filter" \
     --filter-expression "ReadPosRankSum < -8.0" \
     --filter-name "ReadPosRankSum_filter" \
     --filter-expression "ReadPosRankSum > 8.0" \
     --filter-name "MQRankSum_filter" \
     --filter-expression "MQRankSum < -12.5" \
     --filter-name "MQRankSum_filter" \
     --filter-expression "MQRankSum > 12.5" \
     -O SChilense.genotyped.SNP.and.INDEL.5bp.Filter.Applied.vcf

# Remove filtered variants
gatk SelectVariants \
     --variant SChilense.genotyped.SNP.and.INDEL.5bp.Filter.Applied.vcf \
     --reference S_chilense_Hirise.fasta \
     --output SChilense.genotyped.SNP.and.INDEL.5bp.Filter.Removed.vcf \
     --exclude-filtered true

# Hard filtering using vcftools
# Note that the --out call in this function is just the prefix, and so the file will end with recode.vcf which is congruent with the file read into the next function.
vcftools --vcf SChilense.genotyped.SNP.and.INDEL.5bp.Filter.Removed.vcf \
        --remove-indels \
        --recode \
        --recode-INFO-all \
        --out SChilense.genotyped.SNP.Clean.vcf

echo "Finished HardFiltering at $(date)"

# Number of SNPS= After filtering, kept 26247480 out of a possible 28693781 Sites

vcftools --vcf SChilense.genotyped.SNP.Clean.vcf.recode.vcf --recode --recode-INFO-all --maf 0.03 --max-missing 0.5 --min-meanDP 2 --max-meanDP 42 --out SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP>

# Number of SNPS= After filtering, kept 9723226 out of a possible 26247480 Sites
# Number of SNPS after also MaxDP42 = After filtering, kept 9625853 out of a possible 26247480 Sites

module load StdEnv/2023 gcc/12.3 blast+/2.17.0
module load bedtools

# Dustmasker is loaded through bast+, and what I do first is take a renamed version of my reference genome as scaffolds.reduced.fa and dustmask snps.
## dustmask snps in the low complexity regions
dustmasker -in S_chilense_Hirise.fasta -out S_chilense_Hirise.fa.dustmasked.list -outfmt acclist
awk '{split($1,a,">"); start=$2-1; if(start < 0) start=0; print a[2]"\t"start"\t"$3}' S_chilense_Hirise.fa.dustmasked.list > dustmasked.bed #also need to remove -1 values from the bed file

bedtools subtract -a SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.vcf -b dustmasked.bed > SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.vcf
grep "#" SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.vcf > header
cat header SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.vcf > SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf

#Count final number of biallelic snps:
grep -v "^#" SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf|wc -l

#Number of SNPS=9362452
#Number of SNPs after also filtering MaxDP42=9267022

#This is the final VCF file that Anik used for all downstream analysis, and is what yields the .vcf file Remco shared with me.















