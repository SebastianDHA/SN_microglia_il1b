#!/bin/bash
# Create directory for pseudoalignment using Salmon
mkdir -p output/salmon
mkdir -p output/salmon/mapped_reads

cd output/salmon

PROC_DATE=$(date '+%Y-%m-%d')

# Check if a Salmon index exists; otherwise, download decoy-aware partial SA Salmon index from refgenie (Rno v6.0)
# http://refgenomes.databio.org/v3/assets/splash/79168fd950d561cf5ce454dd27593c0af429b32cddce5ce9/salmon_partial_sa_index?tag=default
# For info, see https://combine-lab.github.io/alevin-tutorial/2019/selective-alignment/
for FILE in salmon_partial_sa_index*; do
  if  [ -e "$FILE" ]
  then 
    echo "Salmon index already exists. Skipping download."
    break
  fi
  echo "No Salmon index exists, downloading decoy-aware partial SA Salmon index (Rno 6.0) from refgenie"
  wget -O salmon_partial_sa_index_$PROC_DATE \
  http://refgenomes.databio.org/v3/assets/archive/79168fd950d561cf5ce454dd27593c0af429b32cddce5ce9/salmon_partial_sa_index?tag=default
  tar zxvf salmon_partial_sa_index_$PROC_DATE
  break
done

cd ../

SAMPLE_LIST=sample_number.txt
PROCESSED_READS=fastp/processed_reads
MAPPED_READS=salmon/mapped_reads
RNO_INDEX=salmon/default

echo "Starting decoy-aware, mapping-based quantification with Salmon..."

# Run pseudoalignment with GC- & Sequence-bias modeling for improved accuracy
while read -r line; do
  echo "Processing sample ${line}"
  salmon quant -i $RNO_INDEX -l A \
           -1 $PROCESSED_READS/${line}_R1.fastq.gz \
           -2 $PROCESSED_READS/${line}_R2.fastq.gz \
           --validateMappings \
           --gcBias \
           --seqBias \
           -o $MAPPED_READS/sample_${line}_quant
done < $SAMPLE_LIST

echo Mapping finished $(date '+%Y-%m-%d %H:%M:%S')

# Make directory for tximeta downstream metadata read-in based on Salmon index
mkdir -p salmon/tximeta
