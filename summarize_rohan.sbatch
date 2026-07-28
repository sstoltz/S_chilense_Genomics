#!/bin/bash
#SBATCH --account=def-gagnoned
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --output=logs/log_rohan_summary_10_%J.out
#SBATCH --time=0-0:05 #DD-HH:MM
#SBATCH --mail-user=sstoltz@uoguelph.ca
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

module load StdEnv/2023
module load gcc/12.3


echo -e "Sample\tTheta_outside\tTheta_out_low\tTheta_out_high\tTheta_all\tTheta_all_low\tTheta_all_high\tROH_percent\tNum_ROHs\tTotal_ROH_bp\tMean_ROH_bp\tMedian_ROH_bp\tMax_ROH_bp" > rohan_summary_her>

for f in *.summary.txt
do
    sample=${f%.summary.txt}
    rohfile="${sample}.mid.hmmrohl.gz"

    # Theta estimates
    read tout toutlow touthigh <<< $(grep "Genome-wide theta outside ROH" "$f" | awk '{print $5,$6,$7}')
    read tall talllow tallhigh <<< $(grep "Genome-wide theta inc. ROH" "$f" | awk '{print $5,$6,$7}')

    # Percent genome in ROH
    rohpct=$(grep "Segments in ROH(%)" "$f" | awk '{print $5}')

    if zcat "$rohfile" | grep -q "^none found$"
    then
        nroh=0
        totalbp=0
        meanbp=0
        medianbp=0
        maxbp=0

    else
        # Number of ROHs
        nroh=$(zcat "$rohfile" | awk '/^[0-9]+/ {n++} END{print n+0}')

        # Total ROH length
        totalbp=$(zcat "$rohfile" | awk '/^[0-9]+/ {sum+=$5} END{print sum+0}')

        # Mean ROH length
        meanbp=$(zcat "$rohfile" | awk '/^[0-9]+/ {sum+=$5;n++} END{if(n>0) print sum/n; else print 0}')

        # Median ROH length
        medianbp=$(zcat "$rohfile" | awk '/^[0-9]+/ {print $5}' | sort -n | awk '
        {a[NR]=$1}
        END {
            if (NR%2==1)
                print a[(NR+1)/2]
            else
                print (a[NR/2]+a[NR/2+1])/2
        }')

        # Maximum ROH length
        maxbp=$(zcat "$rohfile" | awk '/^[0-9]+/ {if($5>m)m=$5} END{print m+0}')

    fi

    echo -e "${sample}\t${tout}\t${toutlow}\t${touthigh}\t${tall}\t${talllow}\t${tallhigh}\t${rohpct}\t${nroh}\t${totalbp}\t${meanbp}\t${medianbp}\t${maxbp}" >> rohan_summary_herbarium.tsv

done
