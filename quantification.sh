#!/bin/bash
#SBATCH --job-name=salmon_job
#SBATCH --time=02:00:00
#SBATCH --mem=32G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8

# Usage:
# sbatch quantification.sh <TRIM_DIR> <INDEX_DIR> <TOOLS>

# Define directories and tool paths
TRIM_DIR=$1
INDEX_DIR=$2
TOOLS=$3

OUT_DIR="quants"

SALMON=$TOOLS/salmon-latest_linux_x86_64/bin/salmon

# Create output directory
mkdir -p "$OUT_DIR"

for fn in "$TRIM_DIR"/*.fq.gz; do
    samp=$(basename "$fn")
    echo "Processing sample ${samp}"

    "$SALMON" quant \
        -i "$INDEX_DIR" \
        -l A \
        -r "$fn" \
        -p 8 \
        --validateMappings \
        -o "$OUT_DIR/${samp}_quant"
done