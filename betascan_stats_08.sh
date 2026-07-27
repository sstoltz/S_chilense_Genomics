module load python
module load bcftools
module load plink/2.00-20231024-avx2

#For this analysis I use betascan.
#The purpose is to look for balancing selection maintained overall, and then also if there is emerging balancing selection appearing over time.
#I will run betascan on all southern coastal samples, then for each temporal group of samples of southern coastal S. chilense. 

#My first step is to configure my current snp file to a betascan format using glactools. Note - do not use linkage-pruned file for this.
bcftools +fill-tags SChilense.genotyped.SNP.Clean.12chrom.biallelic.noToco.vcf.gz \
  -Oz -o temporal_only_biallelic.filled.vcf.gz \
  -- -t AN,AC,AF,MAF
bcftools view \
  -i 'AN>=10 && MAF>0.01' \
  temporal_only_biallelic.filled.vcf.gz \
  -Oz -o temporal_filtered.vcf.gz

#Use plink to go from vcf.gz to plink bed file
plink2 --vcf temporal_filtered.vcf.gz --double-id --allow-extra-chr --make-bed --out temporal_only

#Use glactools to generate input from plink to BetaScan
glactools bplink2acf --fai S_chilense_Hirise.fasta.fai temporal_only > temporalSC_only.acf
#Then, I can use glactools to make betascan txt file from the acf.
glactools acf2betascan --fold temporalSC_only.acf | gzip > temporalSC_only.beta.txt.gz

zcat temporalSC_only.beta.txt.gz | awk '
BEGIN {
    file_id = 1;
    prev = -1;
    out = sprintf("all_beta_chr%02d.txt", file_id);
}
{
    if (NR == 1) {
        print $0 > out;
        prev = $1;
        next;
    }

    if ($1 < prev) {
        close(out);
        file_id++;
        out = sprintf("all_beta_chr%02d.txt", file_id);
    }

    print $0 > out;
    prev = $1;
}
'
gzip all_beta_chr*.txt


#To run BetaScan I use python which is loaded, and then access the BetaScan.py script from the correct directory.
#The -i is the input file, the -w is the window surrounding each SNP, -w is the window of bp around each SNP, -fold is because we didnt integrate a true outgroup.
#python BetaScan/BetaScan.py -i temporalSC_only.beta.txt.gz -w 2000 -o temporal_only.beta.out

for f in all_beta_chr*.txt.gz; do
    base=$(basename $f .txt.gz)

    python BetaScan/BetaScan.py \
        -i $f \
        -fold \
        -w 5000 \
        -o ${base}.out
done

#For the temporal bins I need to split the eg_chilense_biallelic SNP file into each temporal bin.

bcftools view \
  -R top_scaffolds.txt \
  -S samples_1925_1949.txt \
  -v snps -m2 -M2 \
  SChilense.genotyped.SNP.Clean.12chrom.biallelic.noToco.vcf.gz \
  -Oz -o samples_1925_1949_only.vcf.gz
bcftools +fill-tags samples_1925_1949_only.vcf.gz \
  -Oz -o samples_1925_1949_only.filled.vcf.gz \
  -- -t AN,AC,AF,MAF
bcftools view \
  -i 'AN>=10 && MAF>0.01' \
  samples_1925_1949_only.filled.vcf.gz \
  -Oz -o samples_1925_1949_only.vcf.gz

bcftools view \
  -R top_scaffolds.txt \
  -S samples_1950_1974.txt \
  -v snps -m2 -M2 \
  SChilense.genotyped.SNP.Clean.12chrom.biallelic.noToco.vcf.gz \
  -Oz -o samples_1950_1974_only.vcf.gz
bcftools +fill-tags samples_1950_1974_only.vcf.gz \
  -Oz -o samples_1950_1974_only.filled.vcf.gz \
  -- -t AN,AC,AF,MAF
bcftools view \
  -i 'AN>=10 && MAF>0.01' \
  samples_1950_1974_only.filled.vcf.gz \
  -Oz -o samples_1950_1974_only.vcf.gz

bcftools view \
  -R top_scaffolds.txt \
  -S samples_1975_1999.txt \
  -v snps -m2 -M2 \
  SChilense.genotyped.SNP.Clean.12chrom.biallelic.noToco.vcf.gz \
  -Oz -o samples_1975_1999_only.vcf.gz
bcftools +fill-tags samples_1975_1999_only.vcf.gz \
  -Oz -o samples_1975_1999_only.filled.vcf.gz \
  -- -t AN,AC,AF,MAF
bcftools view \
  -i 'AN>=10 && MAF>0.01' \
  samples_1975_1999_only.filled.vcf.gz \
  -Oz -o samples_1975_1999_only.vcf.gz

bcftools view \
  -R top_scaffolds.txt \
  -S samples_2000_2024.txt \
  -v snps -m2 -M2 \
  SChilense.genotyped.SNP.Clean.12chrom.biallelic.noToco.vcf.gz \
  -Oz -o samples_2000_2024_only.vcf.gz
bcftools +fill-tags samples_2000_2024_only.vcf.gz \
  -Oz -o samples_2000_2024_only.filled.vcf.gz \
  -- -t AN,AC,AF,MAF
bcftools view \
  -i 'AN>=10 && MAF>0.01' \
  samples_2000_2024_only.filled.vcf.gz \
  -Oz -o samples_2000_2024_only.vcf.gz

plink2 --vcf samples_1925_1949_only.vcf.gz --double-id --allow-extra-chr --make-bed --out samples_1925_1949_only
plink2 --vcf samples_1950_1974_only.vcf.gz --double-id --allow-extra-chr --make-bed --out samples_1950_1974_only
plink2 --vcf samples_1975_1999_only.vcf.gz --double-id --allow-extra-chr --make-bed --out samples_1975_1999_only
plink2 --vcf samples_2000_2024_only.vcf.gz --double-id --allow-extra-chr --make-bed --out samples_2000_2024_only

glactools bplink2acf --fai S_chilense_Hirise.fasta.fai samples_1925_1949_only > samples_1925_1949_only.acf
glactools bplink2acf --fai S_chilense_Hirise.fasta.fai samples_1950_1974_only > samples_1950_1974_only.acf
glactools bplink2acf --fai S_chilense_Hirise.fasta.fai samples_1975_1999_only > samples_1975_1999_only.acf
glactools bplink2acf --fai S_chilense_Hirise.fasta.fai samples_2000_2024_only > samples_2000_2024_only.acf

glactools acf2betascan --fold samples_1925_1949_only.acf | gzip > samples_1925_1949_only.beta.txt.gz
glactools acf2betascan --fold samples_1950_1974_only.acf | gzip > samples_1950_1974_only.beta.txt.gz
glactools acf2betascan --fold samples_1975_1999_only.acf | gzip > samples_1975_1999_only.beta.txt.gz
glactools acf2betascan --fold samples_2000_2024_only.acf | gzip > samples_2000_2024_only.beta.txt.gz

for infile in \
    samples_1925_1949_only.beta.txt.gz \
    samples_1950_1974_only.beta.txt.gz \
    samples_1975_1999_only.beta.txt.gz \
    samples_2000_2024_only.beta.txt.gz
do
    prefix=$(basename "$infile" .beta.txt.gz)
    zcat "$infile" | awk -v prefix="$prefix" '
    BEGIN {
        file_id = 1;
        prev = -1;
        out = sprintf("%s_chr%02d.txt", prefix, file_id);
    }
    {
        if (NR == 1) {
            print $0 > out;
            prev = $1;
            next;
        }

        if ($1 < prev) {
            close(out);
            file_id++;
            out = sprintf("%s_chr%02d.txt", prefix, file_id);
        }

        print $0 > out;
        prev = $1;
    }
    '
    gzip -f ${prefix}_chr*.txt
done

#Now that we have the beta.txt.gz files split by chromosome, we can perform betascan on them.

for f in samples_*_chr*.txt.gz; do
    base=$(basename "$f" .txt.gz)

    python BetaScan/BetaScan.py \
        -i "$f" \
        -fold \
        -w 5000 \
        -o "${base}.out"
done

#Then, I want to merge all chromosome files into files with a Chromosome ID, position and beta score.

for prefix in \
    samples_1925_1949_only \
    samples_1950_1974_only \
    samples_1975_1999_only \
    samples_2000_2024_only \
    all_beta
do
    echo -e "Chromosome\tPosition\tBeta1" > ${prefix}.beta.out

    for chr in $(seq -f "%02g" 1 12); do
        tail -n +2 ${prefix}_chr${chr}.out | \
        awk -v chr="$chr" 'BEGIN{OFS="\t"} {print chr,$0}' \
        >> ${prefix}.beta.out
    done
done

#Remove transient files after to free up room.
rm *_chr*
