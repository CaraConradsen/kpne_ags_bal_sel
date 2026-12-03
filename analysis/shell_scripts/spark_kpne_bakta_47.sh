#!/bin/bash -l
#SBATCH --time=03:00:00                         # 1 hr runtime
#SBATCH --partition=hmq
#SBATCH --account=<account>
#SBATCH --cpus-per-task=4
#SBATCH --mem=30G                               # 10 GB per array task
#SBATCH --array=1-15
#SBATCH --output=spark_bakta_47_%A_%a.out     # unique log per array task
#SBATCH --error=spark_bakta_47_%A_%a.err

GENOME_DIR="/path/to/workspace/kpne_long_reads/subdir_47"
OUTPUT_DIR="/path/to/workspace/lr_kpne_bakta_anno"

mkdir -p "$OUTPUT_DIR"

module load cs1227/bakta/1.11.2

# Get all FASTA files in the directory and store them in an array
GENOMES=($GENOME_DIR/*.fasta)

# Select the genome for this array task
GENOME=${GENOMES[$SLURM_ARRAY_TASK_ID-1]}
GENOME_NAME=$(basename "$GENOME" .fasta)

bakta --db /nobackup/beegfs/databases/bakta/1.11/db \
      --output "$OUTPUT_DIR/$GENOME_NAME" \
      --force \
      --prefix "$GENOME_NAME" \
      --genus Klebsiella \
      --gram "-" \
      --keep-contig-headers \
      --skip-trna \
      --skip-tmrna \
      --skip-rrna \
      --skip-ncrna \
      --skip-ncrna-region \
      --skip-crispr \
      --skip-plot \
      --threads 4 \
      "$GENOME"
