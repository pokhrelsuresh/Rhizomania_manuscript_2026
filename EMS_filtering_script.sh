#!/bin/bash
#SBATCH --job-name="gatk_combine_gvcfs"   # name of this job
#SBATCH -p mem768-low                          # name of the partition (queue) you are submitting to
##SBATCH -N 1                              # number of nodes in this job
#SBATCH -n 10                    # number of cores/tasks in this job, you get all 20 physical cores with 2 threads per core with hyper-threading
###SBATCH -t 01:00:00                       # time allocated for this job hours:mins:seconds
##SBATCH --mail-user=emailAddress         # enter your email address to receive emails
##SBATCH --mail-type=BEGIN,END,FAIL       # will receive an email when job starts, ends or fails
#SBATCH -o "stdout.%j.%N"                 # standard output, %j adds job number to output file name and %N adds the node name
#SBATCH -e "stderr.%j.%N"                 # optional, prints our standard error


# =========================
# User-defined files
# =========================
VCF_IN="3_analysis-ready-snps-indels-filteredGT_biallelic_annotated_merged.vcf"
TX_LIST="unique_52_genes_combined.txt"

OUT1="filtered_52_3_analysis-ready-snps-indels-filteredGT_biallelic_annotated_merged_all_transcript_variants.vcf"
OUT2="filtered_52_3_analysis-ready-snps-indels-filteredGT_biallelic_annotated_merged_EMS_only.vcf"
OUT3="filtered_52_3_analysis-ready-snps-indels-filteredGT_biallelic_annotated_merged.vcf"

echo "Started at $(date)"

########################################
# STEP 1: Variants matching transcripts
########################################
bcftools view "$VCF_IN" | \
awk -v TXFILE="$TX_LIST" '
BEGIN {
    FS="\t"; OFS="\t"
    while ((getline < TXFILE) > 0) tx[$1]=1
}

/^#/ { print; next }

{
    ann=""
    split($8, info, ";")
    for (i in info)
        if (info[i] ~ /^ANN=/) {
            ann = substr(info[i],5)
            break
        }
    if (ann=="") next

    split(ann, annlist, ",")
    split(annlist[1], a, "|")

    transcript = a[7]
    if (transcript in tx)
        print
}
' > "$OUT1"

########################################
# STEP 2: EMS-type transitions only
########################################
bcftools view "$OUT1" | \
awk '
BEGIN { FS="\t"; OFS="\t" }

/^#/ { print; next }

{
    if (($4=="G" && $5=="A") || ($4=="C" && $5=="T"))
        print
}
' > "$OUT2"

########################################
# STEP 3: Impact + distance filtering
########################################
bcftools view "$OUT2" | \
awk '
BEGIN { FS="\t"; OFS="\t" }

/^#/ { print; next }

{
    ann=""
    split($8, info, ";")
    for (i in info)
        if (info[i] ~ /^ANN=/) {
            ann = substr(info[i],5)
            break
        }
    if (ann=="") next

    split(ann, annlist, ",")
    split(annlist[1], a, "|")

    impact = a[3]
    dist   = a[length(a)]

    # Remove LOW
    if (impact == "LOW") next

    # MODIFIER only if <=500 bp
    if (impact == "MODIFIER") {
        if (dist == "" || dist > 500) next
    }

    # Keep only first annotation
    $8 = "ANN=" annlist[1]

    print
}
' > "$OUT3"

echo "Finished at $(date)"
