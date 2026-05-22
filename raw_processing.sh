#! /bin/bash 

#SBATCH --job-name=raw_processing
#SBATCH --time=02:00:00
#SBATCH --mem-per-cpu=10G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8

# Usage:
# sbatch raw_processing.sh <INPUT_DIR> <FASTQC_OUT> <TRIM_OUT> <TOOLS>

# Define directories and tool paths
INPUT_DIR=$1
FASTQC_OUT=$2
TRIMGALORE_OUT=$3
TOOLS=$4

TRIMGALORE=$TOOLS/TrimGalore-0.6.6/trim_galore
CUTADAPT=$TOOLS/cutadapt

# Create output directories
mkdir -p "$FASTQC_OUT"
mkdir -p "$TRIMGALORE_OUT"

for INPUT_FASTQ in "$INPUT_DIR"/*.fastq.gz; do
    echo "Processing $INPUT_FASTQ"

    # FastQC
    "$TOOLS"/FastQC/fastqc -o "$FASTQC_OUT" -t 4 "$INPUT_FASTQ"

    echo "Starting Trim Galore for $INPUT_FASTQ"

    # TrimGalore
    "$TRIMGALORE" \
        -o "$TRIMGALORE_OUT" \
        --cores 4 \
        --path_to_cutadapt "$CUTADAPT" \
        "$INPUT_FASTQ"
done
