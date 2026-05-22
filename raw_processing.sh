#! /bin/bash 

# OPTIONS FOR SLURM ===========================================================>
#SBATCH --job-name=example      # Job name
#SBATCH --time=02:00:00         # Request runtime (hh:mm:ss)
#SBATCH --mem-per-cpu=10G       # Request memory
#SBATCH --ntasks=1              # Number of tasks
#SBATCH --cpus-per-task=8       # Number of cores per task
# OPTIONS FOR SLURM ===========================================================>

# Define tool path
TOOLS=/scratch/leedsomics_tools
TRIMGALORE=$TOOLS/TrimGalore-0.6.6/trim_galore

# Define input FASTQ directory
INPUT_DIR=/scratch/bmbdrw/group_data/group1

# Define output directories
FASTQC_OUT=fastqc_output
TRIMGALORE_OUT=trim_galore_output

# Create output directories if they don't exist
mkdir -p "$FASTQC_OUT"
mkdir -p "$TRIMGALORE_OUT"

for INPUT_FASTQ in "$INPUT_DIR"/*.fastq.gz; do
    echo "Processing $INPUT_FASTQ"

    # Run FastQC
    "$TOOLS"/FastQC/fastqc -o "$FASTQC_OUT" -t 4 "$INPUT_FASTQ"

    echo "Starting Trim Galore for $INPUT_FASTQ"
    # Run Trim Galore with cutadapt path
    "$TRIMGALORE" \
        -o "$TRIMGALORE_OUT" \
        --cores 4 \
        --path_to_cutadapt "$TOOLS/cutadapt" \
        "$INPUT_FASTQ"
done
