#!/bin/bash -l

#SBATCH --job-name=PIRATE_run		    	# A name for the job to be used when Job Monitoring
#SBATCH --time=24:00:00                         # maximum run time for a job hrs:min:sec
#SBATCH --partition=hmq
#SBATCH --ntasks=1                              # number of tasks 
#SBATCH --cpus-per-task=8                      # number of cores
#SBATCH --account=<account>                         # The accounting code - usually named after the PI for a project
#SBATCH --mem=105GB		               	# Memory 
#SBATCH --output=PIRATE_run.%j.out    	        # Standard output and error log
#SBATCH --error=PIRATE_run.%j.err     	        # error

# create and set appropriate temp dir variable for your software
# Define the directory where your genome files are located
GFF_DIR="${WORKSPACE}/kpne_hybrid_260_gffs"
OUTPUT_DIR="${WORKSPACE}/PIRATE_260_hybrid_chr_out"

mkdir -p "$OUTPUT_DIR"

module load PIRATE/1.0.5
module load R/4.4.0

# Check if required R packages are installed and load them
Rscript -e "
packages <- c('ggplot2', 'dplyr', 'ggtree', 'phangorn')
installed <- rownames(installed.packages())
missing <- setdiff(packages, installed)
if (length(missing) > 0) {
  cat('Installing missing packages:', missing, '\\n')
  install.packages(missing, repos = 'https://cran.r-project.org')
} else {
  cat('All packages are already installed.\\n')
}
"

PIRATE -i ${GFF_DIR} -s "95,96,97,98,99,100" -k "--cd-low 100" -t 8 -a -r -o ${OUTPUT_DIR}
