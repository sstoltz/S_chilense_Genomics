#!/bin/bash
# Change directory to the folder containing the files
#cd bwa

# Loop over files with a common ending and run samtools idxstats, flagstat and depth
for file in *_Leehom_trim1bp.sorted.bam; do
    # Define output filename for stats files
      output1="${file%.bam}_alignidxstat.txt"
      output2="${file%.bam}_alignflagstat.txt"
      output3="${file%.bam}_aligndepth.txt"
    # Run samtools stats commands - trying all three
      samtools idxstats "$file" > "$output1" #count number of reads aligned per chromosome/scaffold
      samtools flagstat "$file" > "$output2" #additional stats with samtools flagstat 
    # >> means append rather than overwrite but idk how long these outputs will be so I am just putting them in seperate files. 
      samtools depth -a "$file" > "$output3" #depth per position...coverage...should be approximately 20x.
      awk -v f="${file%.bam}" '{sum += $3} END {print f, "Average coverage:", sum / NR}' "$output3" >> mean_depth.txt
done
