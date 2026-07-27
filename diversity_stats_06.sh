module load bcftools
module load vcftools

#This command filters for only the 12 chromosomes, removes samples 94 and 129 and then refilters for only biallelic snps.
bcftools view \
  -R top_scaffolds.txt \
  -s ^94,129 \
  -m2 -M2 -v snps \
   SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf.gz \
  -Oz -o SChilense.genotyped.SNP.Clean.12chrom.biallelic.noToco.vcf.gz
bcftools index SChilense.genotyped.SNP.Clean.12chrom.biallelic.noToco.vcf.gz

#Now I have a metadata file for only the samples from herb and field collections including the year of collection.
#It is named sample_years.txt.

# generate windows to measure statistics within:
for start in {1925..2022..100}; do
  end=$((start + 99))
  echo "Window $start-$end"
  awk -v s=$start -v e=$end '$2>=s && $2<=e {print $1}' sample_years.txt > samples_${start}_${end}.txt
done

#Here i automate it now to check each window, and output pi within 5kb windows. 
for start in {1925..2022..100}; do
  end=$((start + 99))
  vcftools --gzvcf SChilense.genotyped.SNP.Clean.12chrom.biallelic.noToco.vcf.gz \
           --keep samples_${start}_${end}.txt \
           --window-pi 5000 \
           --out pi_${start}_${end}

  vcftools --gzvcf SChilense.genotyped.SNP.Clean.12chrom.biallelic.noToco.vcf.gz \
           --keep samples_${start}_${end}.txt \
           --het \
           --out obshet_${start}_${end}

  vcftools --gzvcf SChilense.genotyped.SNP.Clean.12chrom.biallelic.noToco.vcf.gz \
           --keep samples_${start}_${end}.txt \
           --TajimaD 5000 \
           --out TajD_${start}_${end}
done
