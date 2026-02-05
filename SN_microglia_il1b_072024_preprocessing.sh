#!/bin/bash
# Make main output directory if it does not exist (-p flag)
mkdir -p output

# Start FastQC quality control analysis
mkdir -p output/fastqc
mkdir -p output/fastqc/fastqc

echo Starting pre-processing FastQC quality control...

fastqc 90-1003430144/00_fastq/*.fastq.gz -o output/fastqc/fastqc

echo FastQC ran without issues $(date '+%Y-%m-%d %H:%M:%S')

# Run multiqc compilation for pre-processing FastQC results
mkdir -p output/fastqc/multiqc
echo Starting multiqc report compilation...

multiqc \
--dirs output/fastqc/fastqc \
--filename output/fastqc/multiqc/preprocess_fastqc_multiqc_report_$PROC_DATE \
--title "Pre-processing FastQC multiqc report $PROC_DATE"

echo multiqc ran without issues $(date '+%Y-%m-%d %H:%M:%S')

# Check if sample number list file exists; else make one for fastp & Salmon processing
FILE=output/sample_number.txt
if [ -e "$FILE" ]; then
    echo "$FILE exists. Skipping sample number list file creation."
else 
    echo "$FILE does not exist. Running R script to create sample number list file"
    # Run R script to create txt file with sample names extracted from individual fastq.gz files
    Rscript scripts/SN_microglia_il1b_072024_sample_number.R
fi

# Create output directory for fastp pre-processing
mkdir -p output/fastp
mkdir -p output/fastp/processed_reads
mkdir -p output/fastp/fastp_output
mkdir -p output/fastp/multiqc

PROC_DATE=$(date '+%Y-%m-%d')
PROC_INPUT=90-1003430144/00_fastq
PROC_OUTPUT=output/fastp/processed_reads
SAMPLE_LIST=output/sample_number.txt

echo Starting fastp processing...

# Iterate over sample list and run fastp for each entry
while read -r line; do
  
  echo Processing sample ${line} $(date '+%Y-%m-%d %H:%M:%S')
  fastp \
  -i $PROC_INPUT/${line}_R1_001.fastq.gz \
  -I $PROC_INPUT/${line}_R2_001.fastq.gz \
  -o $PROC_OUTPUT/${line}_R1.fastq.gz \
  -O $PROC_OUTPUT/${line}_R2.fastq.gz \
  --trim_poly_g -q 20 \
  --thread 4 \
  --dont_overwrite \
  --json output/fastp/fastp_output/fastp_sample_${line}_$PROC_DATE.json \
  --html output/fastp/fastp_output/fastp_sample_${line}_$PROC_DATE.html \
  --report_title "fastp_sample_${line}_$PROC_DATE"

done < $SAMPLE_LIST

echo fastp ran without issues $(date '+%Y-%m-%d %H:%M:%S')
echo Starting multiqc report compilation...

multiqc \
--dirs output/fastp/fastp_output \
--filename output/fastp/fastp_multiqc/postprocess_fastp_multiqc_report_$PROC_DATE \
--title "Post-processing fastp multiqc report $PROC_DATE"

echo multiqc ran without issues $(date '+%Y-%m-%d %H:%M:%S')

# Run post-processing FastQC quality control analysis & compile reports with multiqc
mkdir -p output/fastp/fastqc

echo Starting post-processing FastQC quality control...

fastqc output/fastp/processed_reads/*.fastq.gz -o output/fastp/fastqc

echo FastQC ran without issues $(date '+%Y-%m-%d %H:%M:%S')
echo Starting multiqc report compilation...

multiqc \
--dirs output/fastp/fastqc \
--filename output/fastp/multiqc/postprocess_fastqc_multiqc_report_$PROC_DATE \
--title "Post-processing FastQC multiqc report $PROC_DATE"

echo multiqc ran without issues $(date '+%Y-%m-%d %H:%M:%S')


