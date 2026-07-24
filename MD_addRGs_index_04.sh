#!/bin/bash

#Add read groups based on collection group -- Herb vs Field
#In this file I am working with field samples so the tag will be SchilField, but for herbarium samples the "RGPU" field can be changed to "SchilHerb". 
ls *.bam | sed 's/.bam//' | \
        parallel -j 4 \
                java -Xmx4g -jar $EBROOTPICARD/picard.jar AddOrReplaceReadGroups \
                  INPUT=\{}.bam \
                  OUTPUT=\\{}_RG.bam \
                  RGID={} \
                  RGLB=Generic \
                  RGPL=illumina \
                  RGPU=SchilField \
                  RGSM={} \
                  TMP_DIR=$SCRATCH/picard_tmp \
                  VALIDATION_STRINGENCY=LENIENT

#Mark Duplicates
ls *_RG.bam | sed 's/_RG.bam//' | \
        parallel -j 2 \
                java -Xmx48g -jar $EBROOTPICARD/picard.jar MarkDuplicates \
                  INPUT=\{}_RG.bam \
                  OUTPUT=\{}_RG_MD.bam \
                  METRICS_FILE=\{}_MD_sortedMetrics.txt \
                  REMOVE_DUPLICATES=false \
                  VALIDATION_STRINGENCY=LENIENT \
                  TMP_DIR=$SCRATCH/picard_tmp

for file in *_RG_MD.bam; do
    # Run samtools index command
    samtools index "$file"
done
