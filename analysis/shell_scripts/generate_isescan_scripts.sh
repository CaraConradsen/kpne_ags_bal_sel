#!/bin/bash

# Loop through numbers 1 to 16 and generate a script for each
for i in {1..26}; do
    # Create a new script file based on the number
    SCRIPT_NAME="run_isescan_kpneu_${i}.sh"
    
    # Start writing the script content to the new file
    cat << EOF > "$SCRIPT_NAME"
#!/bin/bash -l

#SBATCH --job-name=isescan_kpneu      # A name for the job to be used when Job Monitoring
#SBATCH --time=03:30:00                         # maximum run time for a job hrs:min:sec
#SBATCH --partition=hmq
#SBATCH --ntasks=1                              # task
#SBATCH --cpus-per-task=2                       # number of cores per MPI rank
#SBATCH --array=1-10                            # 10 tasks, 1 for each batch of 10 files
#SBATCH --account=<account>                         # The accounting code - usually named after the PI for a project
#SBATCH --mem-per-cpu=20000mb                    # Memory per node specification is in MB. It is optional.
#SBATCH --output=isescan_%A_%a.out                       # Standard output and error log
#SBATCH --error=isescan_%A_%a.err                                  # error

# create and set appropriate temp dir variable for your software
# Define the directory where your genome files are located
GENOME_DIR="\${WORKSPACE}/kpne_260_chr_fasta/subdir_${i}"
OUTPUT_DIR="\${WORKSPACE}/kpne_hybrid_isescan"

mkdir -p "\$OUTPUT_DIR"

module load isescan/v1.7.2.3

# Get all FASTA files in the directory and store them in an array
GENOMES=(\${GENOME_DIR}/*.fasta)

# Calculate total number of files
TOTAL_GENOMES=\${#GENOMES[@]}

# Calculate how many files each task will handle (e.g., 10 files per task)
FILES_PER_TASK=1

# Determine the start and end file indices for this task
START_INDEX=\$(( (\$SLURM_ARRAY_TASK_ID - 1) * FILES_PER_TASK ))
END_INDEX=\$(( \$SLURM_ARRAY_TASK_ID * FILES_PER_TASK - 1 ))

# Loop through the subset of files for this task
for ((i=\$START_INDEX; i<=\$END_INDEX && i<\$TOTAL_GENOMES; i++)); do
    GENOME=\${GENOMES[\$i]}

    # Extract the filename without the directory and extension to use as a prefix
    GENOME_NAME=\$(basename "\$GENOME" .fasta)

    # Create a directory for ISEScan output for this genome
    GENOME_OUTPUT_DIR="\$OUTPUT_DIR/\$GENOME_NAME"

    # Run ISEScan with specified arguments and save output in the created directory
    isescan.py --seqfile "\$GENOME" --output "\$GENOME_OUTPUT_DIR" --nthread 2

done
EOF

    echo "Generated script: $SCRIPT_NAME"
done
