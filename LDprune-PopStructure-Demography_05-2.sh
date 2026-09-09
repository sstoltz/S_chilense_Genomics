module load bcftools
module load gatk
module load vcftools
module load admixture

#Since the aDNA samples are impacted by post-mortem damage, and genotypes can have highly variable coverage across the genome, I will start by calculating depth
#of variants for each individual. 

vcftools --vcf SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf --depth --out depth_variants.MaxDP42

vcftools --vcf SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf --site-mean-depth --out mean.depth_variants.MaxDP42

##Code for PCA in plink
module load plink/2.00-20231024-avx2

#First do LD pruning because we want PCA to reflect structure not linkage.
plink2 \
  --vcf SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf \
  --double-id \
  --allow-extra-chr \
  --set-all-var-ids @:# \
  --indep-pairwise 50 10 0.1 \
  --out SChilense.pruned.MaxDP42
  
#after LD pruning and filter with MaxDP42, 832758/9267022 variants remaining after main filters.

#Then we make pgen file in plink using only the variants that weren't pruned from the dataset.
plink2 \
  --vcf SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf \
  --double-id \
  --allow-extra-chr \
  --set-all-var-ids @:# \
  --extract SChilense.pruned.MaxDP42.prune.in \
  --make-pgen \
  --out SChilense.PCA.final.MaxDP42
#This will run the PCA, then I have to plot it in R.
plink2 \
  --pfile SChilense.PCA.final.MaxDP42 \
  --pca \
  --out SChilense.PCA.MaxDP42

#Here I wanted to check for missingness, to see if aDNA samples had lots more missingness than modern ones - this will be plotted in the supplementary material.
plink2 --pfile SChilense.PCA.final.MaxDP42 --missing --out missing_check.MaxDP42

#gzip and index vcf of herbarium and wild S. chilense
bgzip SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf
bcftools index SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf.gz

#Now here is where i deal with the outgroup files Farooq shared with us - I start by indexing the vcfs and then counting the number of snps in each file. 
#subset.polymorphic is the one with 2 southern highland populations, subset_sc has the 2 southern coastal populations, and subset_c has 2 central populations. 

bcftools index outgroup_collection/subset.polymorphic.vcf.gz
bcftools view -H outgroup_collection/subset.polymorphic.vcf.gz | wc -l
#There are 13547262 SNPs in subset.polymorphic.vcf.gz.
bcftools index outgroup_collection/subset_sc.vcf.gz
bcftools view -H outgroup_collection/subset_sc.vcf.gz | wc -l
#30080652 variants in this file
bcftools index outgroup_collection/subset_c.vcf.gz
bcftools view -H outgroup_collection/subset_c.vcf.gz | wc -l
#In original central pop file, we have 30080652 variants.

#The goal is to merge the central, southern highland and southern coastal reference vcfs with the field and herbarium chilense samples
#I do this using bcftools merge. What may be confusing is that for some analyses we use all outgroups, and others we only use the southern highlands.
#First, yield a vcf with herbarium and field samples and only the southern highland outgroup:
bcftools merge SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf.gz outgroup_collection/subset.polymorphic.vcf.gz -Oz \
    -o merged.aDNA.modern.MaxDP42.outgroup.vcf.gz
bcftools view -H merged.aDNA.modern.MaxDP42.outgroup.vcf.gz | wc -l
#In the merged file, we have 21454902 variants. This makes sense so far.

#Then, a vcf merged of the herbrium and field samples and only the central outgroup:
bcftools merge SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf.gz outgroup_collection/subset_c.vcf.gz -Oz \
    -o merged.aDNA.modern.MaxDP42.centraloutgroup.vcf.gz
bcftools view -H merged.aDNA.modern.MaxDP42.centraloutgroup.vcf.gz | wc -l

#And here i am just merging the southern highland (SH) outgroup file with the southern coastal outgroup together: 
bcftools merge merged.aDNA.modern.MaxDP42.outgroup.vcf.gz outgroup_collection/subset_sc.vcf.gz -Oz \
    -o mergedSC.aDNA.modern.MaxDP42.outgroup.vcf.gz
bcftools view -H mergedSC.aDNA.modern.MaxDP42.outgroup.vcf.gz | wc -l
#35367272 variants in above file.

#Then, we merge the SC and SH outgroup file we just created with the central outgroup vcf:
bcftools merge mergedSC.aDNA.modern.MaxDP42.outgroup.vcf.gz outgroup_collection/subset_c.vcf.gz -Oz \
    -o merged_all.aDNA.modern.MaxDP42.outgroup.vcf.gz
bcftools view -H merged_all.aDNA.modern.MaxDP42.outgroup.vcf.gz | wc -l
#In merged_all we have 35367272 variants.

#Indexing these vcfs:
bcftools index mergedSC.aDNA.modern.MaxDP42.outgroup.vcf.gz
bcftools index merged.aDNA.modern.MaxDP42.outgroup.vcf.gz
bcftools index merged_all.aDNA.modern.MaxDP42.outgroup.vcf.gz

# Keep only biallelic sites (remove multiallelic)
bcftools view -m2 -M2 merged.aDNA.modern.MaxDP42.outgroup.vcf.gz \
              -Oz -o merged.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz
bcftools view -H merged.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz | wc -l
#In biallelic merged file we have 21423875 SNPs.
bcftools view -m2 -M2 mergedSC.aDNA.modern.MaxDP42.outgroup.vcf.gz \
              -Oz -o mergedSC.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz
bcftools view -H mergedSC.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz | wc -l
#35302773 variants in above file.
bcftools view -m2 -M2 merged_all.aDNA.modern.MaxDP42.outgroup.vcf.gz \
              -Oz -o merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz
bcftools view -H merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz | wc -l
#In biallelic merged_all file we have 35302773 SNPs.
bcftools view -m2 -M2 merged.aDNA.modern.MaxDP42.centraloutgroup.vcf.gz \
              -Oz -o merged.aDNA.modern.MaxDP42.centraloutgroup.biallelic.vcf.gz
bcftools view -H merged.aDNA.modern.MaxDP42.centraloutgroup.biallelic.vcf.gz | wc -l

# Index the biallelic VCF
bcftools index merged.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz
bcftools index mergedSC.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz
bcftools index merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz
bcftools index merged.aDNA.modern.MaxDP42.centraloutgroup.biallelic.vcf.gz


#Now, we want to restrict the snps to only the 12 chromosomes/top 12 scaffolds. This code extracts the scaffold names and lists them in top_scaffolds.txt.
awk '{print $1"\t1\t"$2}' S_chilense_Hirise.fasta.fai \
| sort -k3,3nr \
| head -n 12 \
> top_scaffolds.txt

#Then we extract the variants that lie within these 12 chromosomes and index the vcf. Here I do this for all the merged vcfs i just made.
bcftools view \
  -R top_scaffolds.txt \
  merged.aDNA.modern.MaxDP42.centraloutgroup.biallelic.vcf.gz \
  -Oz -o merged.aDNA.modern.MaxDP42.centraloutgroup.biallelic.12scaffolds.vcf.gz
bcftools index merged.aDNA.modern.MaxDP42.centraloutgroup.biallelic.12scaffolds.vcf.gz

bcftools view \
  -R top_scaffolds.txt \
  mergedSC.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz \
  -Oz -o mergedSC.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz
bcftools index mergedSC.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz

bcftools view \
  -R top_scaffolds.txt \
  merged.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz \
  -Oz -o merged.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz
bcftools index merged.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz

bcftools view \
  -R top_scaffolds.txt \
  merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.vcf.gz \
  -Oz -o merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz
bcftools index merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz

#####################################################################################################################
# Trimming for Linkage Disequillibrium
#####################################################################################################################
#Need to still do linkage pruning on the merged file.
plink2 \
  --vcf merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz \
  --double-id \
  --allow-extra-chr \
  --set-all-var-ids @:# \
  --indep-pairwise 50 10 0.1 \
  --out merged_all.SChilense.12scaffolds.pruned

#Then we make pgen file in plink using only the variants that weren't pruned from the dataset.
plink2 \
  --vcf merged_all.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz \
  --double-id \
  --allow-extra-chr \
  --set-all-var-ids @:# \
  --extract merged_all.SChilense.12scaffolds.pruned.prune.in \
  --make-pgen \
  --out merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned
#After LD pruning, 35130095/35729482 = 599387 variants remain in merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.

#####################################################################################################################
# PCA
#####################################################################################################################

##This will run the PCA, then I have to plot it in R.
plink2 \
  --pfile merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned \
  --pca allele-wts \
  --out merged_all.SChilense.outgroup.biallelic.12scaffolds.PCA

#####################################################################################################################
# Admixture Analysis
#####################################################################################################################
#Below this outputs a linkage pruned .bed file from the plink pgen file.
plink2 --pfile merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned --make-bed --out merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned

#Now I have to make sure the .bim file created by plink2 has integers as chromosome names because its required by admixture. That's what this awk command does. Then, 
#the cp lines below copy the old .bed and .fam files so they match the name of the reformatted .bim file.
awk '{
  if ($1 ~ /^Scaffold_/) {
    match($1, /Scaffold_([0-9]+)/, arr);
    $1 = arr[1];
  }
  print
}' merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.bim > merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.fixed.bim
cp merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.bed merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.fixed.bed
cp merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.fam merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.fixed.fam

#Then, I make a directory for my admixture output.
mkdir -p admixture_all_12scaffolds_pruned
#Run loop of 8 parallel jobs at a time for admixture, on K=1 to K=10 with 20 reps each, where --cv causes it to compute the cv errors to compute the best K from. 
#--seed and $RANDOM had to be there so it didnt output the same output every single time.
export BEDPREFIX=merged_all.SChilense.outgroup.biallelic.12scaffolds.pruned.fixed.bed
seq 1 10 | parallel -j 8 '
K={}
for REP in $(seq 1 20); do
admixture --cv --seed $RANDOM $BEDPREFIX $K > admixture_all_12scaffolds_pruned/log_K${K}_rep${REP}.out; done'

#####################################################################################################################
# Exclude Tocopillo Samples
#####################################################################################################################
#Based on the PCA and structure analyses, we found out that samples 94 and 129 were closely aligned with the outgroup from Tocopillo, so these were excluded from
#further analyses. Here i begin by excluding them from the data of herbarium, field and the SH outgroup that I will use for Treemix and GRoSS, make sure 
#The resulting file is biallelic and linkage pruned to reduce redundancy among linked SNPs and generate a set of approximately independent markers for population graph inference in Treemix:

bcftools view -s ^94,129 -Oz -o merged.aDNA.noToco.outgroup.12scaffolds.vcf.gz merged.aDNA.modern.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz
bcftools index merged.aDNA.noToco.outgroup.12scaffolds.vcf.gz
bcftools view -H merged.aDNA.noToco.outgroup.12scaffolds.vcf.gz | wc -l
bcftools view -m2 -M2 merged.aDNA.noToco.outgroup.12scaffolds.vcf.gz \
              -Oz -o merged.aDNA.noToco.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz
bcftools view -H merged.aDNA.noToco.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz | wc -l
plink2 \
  --vcf merged.aDNA.noToco.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz \
  --double-id \
  --allow-extra-chr \
  --set-all-var-ids @:# \
  --indep-pairwise 200 25 0.05 \
  --out merged.noToco.outgroup.SChilense.12scaffolds.pruned

#Then we make pgen file in plink using only the variants that weren't pruned from the dataset.
plink2 \
  --vcf merged.aDNA.noToco.MaxDP42.outgroup.biallelic.12scaffolds.vcf.gz \
  --double-id \
  --allow-extra-chr \
  --set-all-var-ids @:# \
  --extract merged.noToco.outgroup.SChilense.12scaffolds.pruned.prune.in \
  --make-pgen \
  --out merged.SChilense.noToco.outgroup.biallelic.12scaffolds.pruned

#####################################################################################################################
# Treemix
#####################################################################################################################
#Here I use the linkage pruned pgen/pfile and make a .bed file out of it for input into Treemix. 
plink2 --pfile merged.SChilense.noToco.outgroup.biallelic.12scaffolds.pruned --make-bed --out merged.SChilense.noToco.outgroup.biallelic.12scaffolds.pruned

#Here using glactools by G. Renaud to transition plink2 format to allele count file for treemix:
glactools bplink2acf --fai S_chilense_Hirise.fasta.fai merged.SChilense.noToco.outgroup.biallelic.12scaffolds.pruned > chilense.outgroup_noToco_pruned.acf

#See popmap-herbsplit-1.txt file to see how it lists all individual names in column 1 and then all population names in column 2.
glactools meld -f popmap-herbsplit-1.txt chilense.outgroup_noToco_pruned.acf > chilense.pop.outgroup.noToco.pruned.acf
glactools acf2treemix --noroot chilense.pop.outgroup.noToco.pruned.acf | gzip > treemix_input.noToco.txt.gz

treemix -i treemix_input.noToco.txt.gz -root SH -k 500 -m 0 -o treemix_out.noToco_m0
treemix -i treemix_input.noToco.txt.gz -root SH -k 500 -m 1 -o treemix_out.noToco_m1
treemix -i treemix_input.noToco.txt.gz -root SH -k 500 -m 2 -o treemix_out.noToco_m2
treemix -i treemix_input.noToco.txt.gz -root SH -k 500 -m 3 -o treemix_out.noToco_m3
treemix -i treemix_input.noToco.txt.gz -root SH -k 500 -m 4 -o treemix_out.noToco_m4
treemix -i treemix_input.noToco.txt.gz -root SH -k 500 -m 5 -o treemix_out.noToco_m5
echo "Finished Treemix Runs"

#####################################################################################################################
# GRoSS
#####################################################################################################################
#Now here i use glactools to transform the vcf that not pruned into an acf which is then converted to the format needed for GRoSS.
#I have to do this separately for the original vcf of southern coastal herbarium and field samples, and then for the outgroup samples.
#And we need to modify the original vcf so that it has 12 chromosomes and no Tocopillo samples.

#First remove Tocopillo samples, only need to do this in original vcf, but make both biallelic: 
#bcftools view -s ^94,129 -Oz -o modern.aDNA.noToco.vcf.gz SChilense.genotyped.SNP.Clean.MAF.MAXMiss.MinDP.MaxDP42.recode.dustmasked.headers.vcf.gz
#bcftools index modern.aDNA.noToco.vcf.gz
#bcftools view -H modern.aDNA.noToco.vcf.gz | wc -l
#bcftools view -m2 -M2 modern.aDNA.noToco.vcf.gz \
#              -Oz -o modern.aDNA.noToco.biallelic.vcf.gz
#bcftools view -H modern.aDNA.noToco.biallelic.vcf.gz | wc -l
#bcftools index modern.aDNA.noToco.biallelic.vcf.gz

#bcftools view -m2 -M2 outgroup_collection/subset.polymorphic.vcf.gz \
#              -Oz -o SHoutgroup.biallelic.vcf.gz
#bcftools view -H SHoutgroup.biallelic.vcf.gz | wc -l
#bcftools index SHoutgroup.biallelic.vcf.gz

#Second, restrict to 12 chromosomes, do this for both original vcf and the outgroup vcf: 
#bcftools view \
#  -R top_scaffolds.txt \
#  modern.aDNA.noToco.biallelic.vcf.gz \
#  -Oz -o modern.aDNA.noToco.biallelic.12scaffolds.vcf.gz
#bcftools index modern.aDNA.noToco.biallelic.12scaffolds.vcf.gz

#bcftools view \
#  -R top_scaffolds.txt \
#  SHoutgroup.biallelic.vcf.gz \
#  -Oz -o SHoutgroup.biallelic.12scaffolds.vcf.gz
#bcftools index SHoutgroup.biallelic.12scaffolds.vcf.gz

#Use glactools to create separate acfs: 
#glactools vcfm2acf --fai S_chilense_Hirise.fasta.fai modern.aDNA.noToco.biallelic.12scaffolds.vcf.gz > modern.aDNA.noToco.biallelic.12scaffolds.acf
#glactools vcfm2acf --fai S_chilense_Hirise.fasta.fai SHoutgroup.biallelic.12scaffolds.vcf.gz > SHoutgroup.biallelic.12scaffolds.acf


#Use glactools to merge these acfs using glactools intersect: 
#glactools intersect modern.aDNA.noToco.biallelic.12scaffolds.acf SHoutgroup.biallelic.12scaffolds.acf > chilense.outgroup_noToco.acf

#See popmap-herbsplit-1.txt file to see how it lists all individual names in column 1 and then all population names in column 2.
#glactools meld -f popmap-herbsplit-1.txt chilense.outgroup_noToco.acf > chilense.pop.outgroup.noToco.acf
#glactools acf2gross --noroot chilense.pop.outgroup.noToco.acf > chilense.outgroup.pop.gross.txt

#Move into GRoSS directory is needed to run the GRoSS.R R script. 
cd GRoSS
Rscript GRoSS.R -e ../chilense.outgroup.pop.gross.txt -r ../gross.noToco_m1_input.graph -o ../chilense.noToco.m1.outgroup.noprune.gross.stats.tsv -s
