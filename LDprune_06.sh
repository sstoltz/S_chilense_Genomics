#Since the aDNA samples are impacted by post-mortem damage, and genotypes can have highly variable coverage across the genome, I will start by calculating depth
#of variants for each individual. 

#vcftools --vcf SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf --depth --out depth_variants.MaxDP42

#vcftools --vcf SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf --site-mean-depth --out mean.depth_variants.MaxDP42

##Code for PCA in plink
module load plink/2.00-20231024-avx2

#First do LD pruning because we want PCA to reflect structure not linkage.
#plink2 \
#  --vcf SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf \
#  --double-id \
#  --allow-extra-chr \
#  --set-all-var-ids @:# \
#  --indep-pairwise 50 10 0.1 \
#  --out SChilense.pruned.MaxDP42

#after LD pruning 8518826/9362452 variants removed = result is 843626 SNPs.
#after LD pruning and filter with MaxDP42, 832758/9267022 variants remaining after main filters.

#Then we make pgen file in plink using only the variants that weren't pruned from the dataset.
#plink2 \
#  --vcf SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf \
#  --double-id \
#  --allow-extra-chr \
#  --set-all-var-ids @:# \
#  --extract SChilense.pruned.MaxDP42.prune.in \
#  --make-pgen \
#  --out SChilense.PCA.final.MaxDP42
#This will run the PCA, then I have to plot it in R.
#plink2 \
#  --pfile SChilense.PCA.final.MaxDP42 \
#  --pca \
#  --out SChilense.PCA.MaxDP42

#Here I wanted to check for missingness, to see if aDNA samples had lots more missingness than modern ones.
#plink2 --pfile SChilense.PCA.final.MaxDP42 --missing --out missing_check.MaxDP42
#bgzip SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf
#bcftools index SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf.gz
#bcftools index outgroup_collection/subset.polymorphic.vcf.gz
#bcftools view -H outgroup_collection/subset.polymorphic.vcf.gz | wc -l
#There are 13547262 SNPs in subset.polymorphic.vcf.gz.
#bcftools index outgroup_collection/subset_sc.vcf.gz
#bcftools view -H outgroup_collection/subset_sc.vcf.gz | wc -l
#30080652 variants in this file
#bcftools index outgroup_collection/subset_c.vcf.gz
#bcftools view -H outgroup_collection/subset_c.vcf.gz | wc -l
#In original central pop file, we have 30080652 variants.
#bcftools merge SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf.gz outgroup_collection/subset_c.vcf.gz -Oz \
#    -o merged.aDNA.modern.MaxDP42.centraloutgroup.vcf.gz
#bcftools view -H merged.aDNA.modern.MaxDP42.centraloutgroup.vcf.gz | wc -l
#bcftools merge merged.aDNA.modern.MaxDP42.outgroup.vcf.gz outgroup_collection/subset_sc.vcf.gz -Oz \
#    -o mergedSC.aDNA.modern.MaxDP42.outgroup.vcf.gz
#bcftools view -H merged.aDNA.modern.MaxDP42.outgroup.vcf.gz | wc -l
#In the merged file, we have 21454902 variants. This makes sense so far.
#bcftools view -H mergedSC.aDNA.modern.MaxDP42.outgroup.vcf.gz | wc -l
#35367272 variants in above file.
#bcftools merge mergedSC.aDNA.modern.MaxDP42.outgroup.vcf.gz outgroup_collection/subset_c.vcf.gz -Oz \
#    -o merged_all.aDNA.modern.MaxDP42.outgroup.vcf.gz
#bcftools view -H merged_all.aDNA.modern.MaxDP42.outgroup.vcf.gz | wc -l
#In merged_all we have 35367272 variants.
#bcftools index mergedSC.aDNA.modern.MaxDP42.outgroup.vcf.gz
#In the mega merged file, we have XXX variants.
#bcftools index merged.aDNA.modern.MaxDP42.outgroup.vcf.gz
#bcftools index merged_all.aDNA.modern.MaxDP42.outgroup.vcf.gz

# Keep only biallelic sites (remove multiallelic)
#bcftools view -m2 -M2 merged.aDNA.modern.MaxDP42.centraloutgroup.vcf.gz \
#              -Oz -o merged.aDNA.modern.MaxDP42.centraloutgroup.biallelic.vcf.gz
#bcftools view -H merged.aDNA.modern.MaxDP42.centraloutgroup.biallelic.vcf.gz | wc -l
#In biallelic merged file we have 21423875 SNPs.
#bcftools view -m2 -M2 mergedSC.aDNA.modern.MaxDP42.outgroup.vcf.gz \
#              -Oz -o mergedSC.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz
#bcftools view -H mergedSC.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz | wc -l
#35302773 variants in above file.
#bcftools view -m2 -M2 merged_all.aDNA.modern.MaxDP42.outgroup.vcf.gz \
#              -Oz -o merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz
#bcftools view -H merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz | wc -l
#In biallelic merged_all file we have 35302773 SNPs.

# Index the biallelic VCF
#bcftools index merged.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz
#bcftools index mergedSC.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz
#bcftools index merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz
#bcftools index merged.aDNA.modern.MaxDP42.centraloutgroup.biallelic.vcf.gz

#Need to still do linkage pruning on the merged file.

#plink2 \
#  --vcf merged.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz \
#  --double-id \
#  --allow-extra-chr \
#  --set-all-var-ids @:# \
#  --indep-pairwise 50 10 0.1 \
#  --out merged.SChilense.pruned.MaxDP42

#after LD pruning ** variants removed = 2105381 variants loaded from merged.SChilense.PCA.final.pvar SNPs.
#after LD pruning 2094001 variants loaded from merged.SChilense.pruned.MaxDP42

#Then we make pgen file in plink using only the variants that weren't pruned from the dataset.
#plink2 \
#  --vcf merged.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz \
#  --double-id \
#  --allow-extra-chr \
#  --set-all-var-ids @:# \
#  --extract merged.SChilense.pruned.MaxDP42.prune.in \
#  --make-pgen \
#  --out merged.SChilense.MaxDP42.PCA.final
##This will run the PCA, then I have to plot it in R.
#plink2 \
#  --pfile merged.SChilense.MaxDP42.PCA.final \
#  --pca \
#  --out merged.SChilense.MaxDP42.PCA

#plink2 --pfile merged.SChilense.MaxDP42.PCA.final --make-bed --out merged.SChilense.MaxDP42.pruned

#awk '{print $1"\t1\t"$2}' S_chilense_Hirise.fasta.fai \
#| sort -k3,3nr \
#| head -n 12 \
#> top_scaffolds.txt

#bcftools view \
#  -R top_scaffolds.txt \
#  merged.aDNA.modern.MaxDP42.centraloutgroup.biallelic.vcf.gz \
#  -Oz -o merged.aDNA.modern.MaxDP42.centraloutgroup.biallelic.12scaffolds.vcf.gz
#bcftools index merged.aDNA.modern.MaxDP42.centraloutgroup.biallelic.12scaffolds.vcf.gz

#exclude samples 94 and 129 because these are Tocopillo samples...
#bcftools view -s ^94,129 -Oz -o merged.aDNA.noToco.centraloutgroup.12scaffolds.vcf.gz merged.aDNA.modern.MaxDP42.centraloutgroup.biallelic.12scaffolds.vcf.gz
#bcftools index merged.aDNA.noToco.centraloutgroup.12scaffolds.vcf.gz
#bcftools view -H merged.aDNA.noToco.centraloutgroup.12scaffolds.vcf.gz | wc -l
#bcftools view -m2 -M2 merged.aDNA.noToco.centraloutgroup.12scaffolds.vcf.gz \
#              -Oz -o merged.aDNA.noToco.MaxDP42.centraloutgroup.biallelic.12scaffolds.vcf.gz
#bcftools view -H merged.aDNA.noToco.MaxDP42.centraloutgroup.biallelic.12scaffolds.vcf.gz | wc -l


#bcftools view \
#  -R top_scaffolds.txt \
#  mergedSC.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz \
#  -Oz -o mergedSC.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz
#bcftools index mergedSC.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz

#bcftools view \
#  -R top_scaffolds.txt \
#  merged.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz \
#  -Oz -o merged.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz
#bcftools index merged.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz

#bcftools view \
#  -R top_scaffolds.txt \
#  merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz \
#  -Oz -o merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz
#bcftools index merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz

#plink2 \
#  --vcf merged.aDNA.noToco.MaxDP42.centraloutgroup.biallelic.12scaffolds.vcf.gz \
#  --double-id \
#  --allow-extra-chr \
#  --set-all-var-ids @:# \
#  --indep-pairwise 200 25 0.05 \
#  --out merged.noToco.centraloutgroup.SChilense.12scaffolds.pruned

#after LD pruning 34519239/35130095 variants removed = 610856 variants loaded from merged.SChilense.PCA.final.pvar SNPs.
#after LD pruning 610856 variants loaded from merged.all.SChilense.pruned.MaxDP42

#Then we make pgen file in plink using only the variants that weren't pruned from the dataset.
#plink2 \
#  --vcf merged.aDNA.noToco.MaxDP42.centraloutgroup.biallelic.12scaffolds.vcf.gz \
#  --double-id \
#  --allow-extra-chr \
#  --set-all-var-ids @:# \
#  --extract merged.noToco.centraloutgroup.SChilense.12scaffolds.pruned.prune.in \
#  --make-pgen \
#  --out merged.SChilense.noToco.centraloutgroup.biallelic.12scaffolds.pruned
#After LD pruning, 35130095/35729482 = 599387 variants remain in merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.
#Now here i make a bed out of the vcf that not pruned so i can use it in GRoSS.
#plink2 --vcf merged.aDNA.noToco.MaxDP42.centraloutgroup.biallelic.12scaffolds.vcf.gz --make-bed --out merged.SChilense.noToco.centraloutgroup.biallelic.12scaffolds
#plink2 --pfile merged.SChilense.noToco.centraloutgroup.biallelic.12scaffolds.pruned --make-bed --out merged.SChilense.noToco.centraloutgroup.biallelic.12scaffolds.pruned

##This will run the PCA, then I have to plot it in R.
#plink2 \
#  --pfile merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned \
#  --pca allele-wts \
#  --out merged_all.SChilense.outgroup.biallelic.12scaffolds.PCA

#plink2 \
#  --vcf merged.aDNA.noToco.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz \
#  --double-id \
#  --allow-extra-chr \
#  --set-all-var-ids @:# \
#  --indep-pairwise 200 25 0.05 \
#  --out merged.all.noToco.SChilense.12scaffolds.pruned

#after LD pruning 34519239/35130095 variants removed = 610856 variants loaded from merged.SChilense.PCA.final.pvar SNPs.
#after LD pruning 610856 variants loaded from merged.all.SChilense.pruned.MaxDP42

#Then we make pgen file in plink using only the variants that weren't pruned from the dataset.
#plink2 \
#  --vcf merged.aDNA.noToco.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz \
#  --double-id \
#  --allow-extra-chr \
#  --set-all-var-ids @:# \
#  --extract merged.all.noToco.SChilense.12scaffolds.pruned.prune.in \
#  --make-pgen \
#  --out merged.SChilense.noToco.12scaffolds.pruned
##This will run the PCA, then I have to plot it in R.
#plink2 \
#  --pfile mergedSC.SChilense.MaxDP42.12scaffolds.pruned \
#  --pca allele-wts \
#  --out mergedSC.SChilense.MaxDP42.PCA

#plink2 --pfile merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned --make-bed --out merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned
#plink2 --vcf merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz --make-bed --out merged_all.SChilense.MaxDP42.outgroup.biallelic.12scaffolds

#Now I have to make sure the .bim file created has integers as chromosome names because its required by admixture. That's what this awk command does.
#awk '{
#  if ($1 ~ /^Scaffold_/) {
#    match($1, /Scaffold_([0-9]+)/, arr);
#    $1 = arr[1];
#  }
#  print
#}' merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.bim > merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.fixed.bim
#cp merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.bed merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.fixed.bed
#cp merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.fam merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.fixed.fam

#mkdir -p admixture_all_12scaffolds_pruned
#export BEDPREFIX=merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.fixed.bed
#seq 1 10 | parallel -j 8 '
#K={}
#for REP in $(seq 1 20); do
#admixture --cv --seed $RANDOM $BEDPREFIX $K > admixture_all_12scaffolds_pruned/log_K${K}_rep${REP}.out; done'

#Here using glactools by G. Renaud to transition plink2 format to allele count file for treemix:
#glactools bplink2acf --fai S_chilense_Hirise.fasta.fai merged.SChilense.noToco.centraloutgroup.biallelic.12scaffolds.pruned > chilense.centraloutgroup_noToco_pruned.acf
#glactools bplink2acf --fai S_chilense_Hirise.fasta.fai merged.SChilense.noToco.centraloutgroup.biallelic.12scaffolds > chilense.centraloutgroup_noToco.acf


#before I do this i need to make sure its biallelic snps and that there are only 12 scaffolds... or else it gets troublesome.

#glactools meld -f popmap-herbsplit.txt chilense.centraloutgroup_noToco_pruned.acf > chilense.pop.centraloutgroup.noToco.pruned.acf
#glactools acf2treemix --noroot chilense.pop.centraloutgroup.noToco.pruned.acf | gzip > treemix_input.central.noToco.txt.gz

#glactools meld -f popmap.all.txt chilense_all.acf > chilense.pop.all.acf
#glactools meld -f popmap.txt chilense.acf > chilense.pop.acf
#Program acf2treemix wrote 1396 out of 358185 terminated gracefully
#glactools acf2treemix --noroot chilense.pop.Paposo-Taltal.acf | gzip > treemix_input-1.txt.gz
#treemix -i treemix_input.txt.gz -root SH -k 500 -m 0 -o treemix_out_m0
#treemix -i treemix_input.txt.gz -root SH -k 500 -m 1 -o treemix_out_m1
#treemix -i treemix_input.txt.gz -root SH -k 500 -m 2 -o treemix_out_m2
#treemix -i treemix_input.txt.gz -root SH -k 500 -m 3 -o treemix_out_m3
#treemix -i treemix_input.txt.gz -root SH -k 500 -m 4 -o treemix_out_m4
#treemix -i treemix_input.txt.gz -root SH -k 500 -m 5 -o treemix_out_m5
treemix -i treemix_input.central.noToco.txt.gz -root Central -k 500 -m 0 -o treemix_out.central.noToco_m0
treemix -i treemix_input.central.noToco.txt.gz -root Central -k 500 -m 1 -o treemix_out.central.noToco_m1
treemix -i treemix_input.central.noToco.txt.gz -root Central -k 500 -m 2 -o treemix_out.central.noToco_m2
treemix -i treemix_input.central.noToco.txt.gz -root Central -k 500 -m 3 -o treemix_out.central.noToco_m3
treemix -i treemix_input.central.noToco.txt.gz -root Central -k 500 -m 4 -o treemix_out.central.noToco_m4
treemix -i treemix_input.central.noToco.txt.gz -root Central -k 500 -m 5 -o treemix_out.central.noToco_m5
echo "Finished Treemix Runs"

#Use glactools to convert acf to gross format by Fernando Racimo.
#glactools acf2gross --noroot chilense.pop.acf > chilense.pop.gross.txt
glactools meld -f popmap-herbsplit.txt chilense.centraloutgroup_noToco.acf > chilense.pop.centraloutgroup.noToco.acf
glactools acf2gross --noroot chilense.pop.centraloutgroup.noToco.acf > chilense.centraloutgroup.pop.gross.txt

#cd GRoSS
#Rscript GRoSS.R -e ../chilense.pop.all.gross.txt -r ../gross_m1_input.graph -o ../chilense.gross.stats.tsv -s
#Rscript GRoSS.R -e ../chilense.pop.gross.txt -r ../gross.noToco_m1_input.graph -o ../chilense.noToco.m1.noprune.gross.stats.tsv -s
#Rscript GRoSS.R -e ../chilense.centraloutgroup.pop.gross.txt -r ../gross.noToco_m2_centraloutgroup.input.graph -o ../chilense.noToco.m2.centraloutgroup.noprune.gross.stats.tsv -s
#Above I was getting errors because you have to run gross within its directory... hopefully this works. 

#Use glactools to generate input from plink to BetaScan
glactools acf2betascan chilense.centraloutgroup_noToco.acf | gzip > chilense.centraloutgroup_noToco.beta.gz
glactools acf2betascan chilense.centraloutgroup_noToco.acf | gzip > chilense.SHoutgroup_noToco.beta.gz

#This line below creates a .vcf from the linkage pruned file and so i can use this for my sPCA:
#plink2 --pfile merged.SChilense.MaxDP42.PCA.final --allow-extra-chr --export vcf id-paste=iid  --out merged.SChilense.allpruned
#bgzip merged.SChilense.allpruned.vcf
#tabix -p vcf merged.SChilense.allpruned.vcf.gz

