#!/bin/bash -l
#SBATCH --job-name=gubbins_pang_kpneu
#SBATCH --time=10-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=75
#SBATCH --mem=125G
#SBATCH --account=<account>
#SBATCH --output=gubbins_pang_kpneu_%j.out
#SBATCH --error=gubbins_pang_kpneu_%j.err

module use /cm/shared/easybuild/modules/all

module load GCCcore/12.2.0
module load Gubbins/3.3.5-foss-2022b

run_gubbins.py \
    --threads 75 \
    --iterations 10 \
    --first-tree-builder fasttree \
    --tree-builder raxml \
    --bootstrap 100 \
    --no-cleanup \
    --prefix /path/to/workspace/bootstrapped_pang_gubbins/boot_gub_pang_100 \
    /path/to/workspace/bootstrapped_pang_gubbins/core_genome_aln.fa
	
