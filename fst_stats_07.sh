module load bcftools
module load vcftools

#I already have files with the sample names in them for each time period generated from diversity_stats_o6.sh, so now I can just use these again in a nested loop.
periods=(
  "1925_1949"
  "1950_1974"
  "1975_1999"
  "2000_2024"
)

for ((i=0; i<${#periods[@]}-1; i++)); do
  for ((j=i+1; j<${#periods[@]}; j++)); do

    p1=${periods[$i]}
    p2=${periods[$j]}

    vcftools \
      --gzvcf SChilense.genotyped.SNP.Clean.12chrom.biallelic.noToco.vcf.gz \
      --weir-fst-pop samples_${p1}.txt \
      --weir-fst-pop samples_${p2}.txt \
      --out Fst_${p1}_vs_${p2}

  done
done
