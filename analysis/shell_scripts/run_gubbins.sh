#!/bin/bash -l

#SBATCH --job-name=gubbins_kpneu
#SBATCH --time=5-00:00:00
#SBATCH --partition=hmq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --account=<account>
#SBATCH --mem=128G
#SBATCH --output=gubbins_kpneu_%j.out
#SBATCH --error=gubbins_kpneu_%j.err

cd /path/to/workspace/bootstrapped_gubbins || exit 1

module load Gubbins/3.3.5-foss-2023a.lua

time run_gubbins.py \
    --threads 24 \
    --resume \
    --iterations 20 \
    --first-tree-builder fasttree \
    --tree-builder raxml \
    --bootstrap 1000 \
    --no-cleanup \
    --prefix boot_gub_1000 \
    core_genome_aln.fa
