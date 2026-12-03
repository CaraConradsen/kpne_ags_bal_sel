#!/bin/bash -l

#SBATCH --job-name=PIRATE_run		    	# A name for the job to be used when Job Monitoring
#SBATCH --time=48:00:00                         # maximum run time for a job hrs:min:sec
#SBATCH --partition=hmq
#SBATCH --ntasks=1                              # number of tasks 
#SBATCH --cpus-per-task=8                      # number of cores
#SBATCH --account=<account>                         # The accounting code - usually named after the PI for a project
#SBATCH --mem=175GB		               	# Memory 
#SBATCH --output=PIRATE_run.%j.out    	        # Standard output and error log
#SBATCH --error=PIRATE_run.%j.err     	        # error

# create and set appropriate temp dir variable for your software
# Define the directory where your genome files are located
GFF_DIR="${WORKSPACE}/kpne_hybrid_260_gffs"
OUTPUT_DIR="${WORKSPACE}/PIRATE_260_hybrid_chr_hps0.6_out"

mkdir -p "$OUTPUT_DIR"

module load PIRATE/1.0.5

PIRATE -i ${GFF_DIR} -s "95,96,97,98,99,100" -k "--cd-low 100 --hsp-len 0.6" -t 8 -a -r -o ${OUTPUT_DIR}
