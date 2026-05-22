#!/bin/bash
#SBATCH --job-name=salmon_job
#SBATCH --time=02:00:00
#SBATCH --mem=32G
#SBATCH --nodes=1
#SBATCH --ntasks=8

TOOLS=/scratch/leedsomics_tools

#!/bin/bash
for fn in /scratch/qvsg0202/trim_galore_output/*.fq.gz;
do
samp=`basename ${fn}`
echo "Processing sample ${samp}"
"$TOOLS"/salmon-latest_linux_x86_64/bin/salmon quant \
         -i /scratch/qvsg0202/salmon_index \
         -l A \
         -r ${fn} \
         -p 8 --validateMappings \
         -o quants2/${samp}_quant
done 

