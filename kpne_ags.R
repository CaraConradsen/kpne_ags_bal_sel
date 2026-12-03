# ########################################################## ####
# Selection on AG in KLEBSIELLA                              ####
# Author:    Cara Conradsen                                  ####
# ########################################################## ####

# Script purpose ####
# To investigate accessory genes (AGs) in Klebsiella pneumonia

# This script sources each step of the analysis in order.

# Environment set-up ####
# Load in dependencies and create subdirectories

# import vcf R scripts from the analysis subdirectory
invisible(# removes verbose warnings
  AG_analysis <- list.files("./analysis/general", 
                             full.names = T,
                            pattern =".R",
                             recursive = T)) 
invisible(sapply(
  AG_analysis, 
  source)
)

# library(remotes)
# remotes::install_version("rlang", version = "1.1.2")
# remotes::install_version("dplyr", version = "1.1.3")
# Package dependencies
# this function attaches libraries, but also checks and installs missing packages
packages <- c("ape","Biostrings","BSgenome", "doParallel","data.table", "castor", "MASS", "yyjsonr",
              "eulerr","foreach","GenomicRanges","gUtils","ggnewscale", "RCy3", "pBrackets","png",
              "msaR","shape", "ade4", "genoPlotR","MASS","phangorn","plotrix","VennDiagram", "plotrix",
              "ggiraph","htmlwidgets","igraph", "jsonlite","plyranges","pegas", "phyloseq", "psych",
              "phytools","RColorBrewer","rtracklayer", "seqinr","stats","stringr", "vegan",
              "vioplot", "homoplasyFinder", "grid", "gridBase", "eulerr", "xlsx","caper",
              "openxlsx", "beeswarm", "dendextend", "treeWAS", "trackViewer", "parallel")


# load in functions, uses BiocManager::install which handles both 
# CRAN and Bioconductor packages
load_packages(packages)


# set data.table threads
setDTthreads(threads = detectCores()-2)

# Set up parallel backend 
num_cores <- detectCores()-2

# create output directories
outdir_fig <- "./output/figures"
outdir_dat <- "./output/data"
outdir_xlsx <- "./output/results_xlsx"

if (file.exists(outdir_fig)==FALSE){
  dir.create(outdir_fig, recursive = TRUE)
}
if (file.exists(outdir_dat)==FALSE){
  dir.create(outdir_dat, recursive = TRUE)
}
if (file.exists(outdir_xlsx)==FALSE){
  dir.create(outdir_xlsx, recursive = TRUE)
}
if (file.exists(paste0(outdir_fig, "/ms_eps"))==FALSE){
  dir.create(paste0(outdir_fig, "/ms_eps"), recursive = TRUE)
}
if (file.exists(paste0(outdir_fig, "/ms_pdf"))==FALSE){
  dir.create(paste0(outdir_fig, "/ms_pdf"), recursive = TRUE)
}

# Steps wrapped in if (FALSE) call external software (WSL, msprime), read data
# outside this repository or run on the HPC. Their outputs are read from
# ./output/data by the steps that follow.

# 0. Workflow diagram ####
source("./analysis/00_workflow_diagram/ag_mge_pipeline.R")

# 1. Check hybrid assemblies ####
if (FALSE) {
  source("./analysis/01_checking_hybrid_assemblies/hybrid_assemblies_qc.R")
}

# 2. Remove clones ####
source("./analysis/02_remove_clones/id_and_rm_clones.R")

# 4. Assemble datasets ####
source("./analysis/04_assemblying_datasets/clean_faa_rep_eggnog.R") # faa for eggNOG-mapper
source("./analysis/04_assemblying_datasets/pangenome_full_annotation.R")

# 5. Pangraph synteny ####
if (FALSE) {
  source("./analysis/05_pangraph/pangraph.R") # runs pangraph in WSL
}
source("./analysis/05_pangraph/find_backbone_pairs_regions.R")

# 6. piS and segregating sites ####
source("./analysis/06_piS_estimates_seg_sites/core_theta.R")
source("./analysis/06_piS_estimates_seg_sites/obs_ag_vals.R")

# 7. HGT, synteny and AG sets ####
source("./analysis/07_hgt_synteny_ag_sets/stepwise_filtering_all_genes.R")
source("./analysis/07_hgt_synteny_ag_sets/get_ag_num_syn_sites.R")

# 8. msprime: estimate alpha and theta ####
# python scripts in ./analysis/python
if (FALSE) {
  source("./analysis/08_msprime_sim_alpha_theta/01_sim_alpha.R")
  source("./analysis/08_msprime_sim_alpha_theta/02_run_theta_hat.R")
}

# 9. Empirical vs neutral distribution ####
# HPC: run_neutral_expectation.sh runs neutral_expectation_hpc.R,
# run_theta_grid.sh runs neutral_expectation_hpc_theta_grid.R
source("./analysis/09_emprical_vs_neutral_dist/convergence_diagnostic.R")
source("./analysis/09_emprical_vs_neutral_dist/fdr_correction.R")
source("./analysis/09_emprical_vs_neutral_dist/detection_power.R")
source("./analysis/09_emprical_vs_neutral_dist/back_of_the_env_generations.R")

# 10. Outlier function ####
#               Goldfinder co-occurrence ####
source("./analysis/10_outlier_function/goldfinder.R")
source("./analysis/10_outlier_function/goldfinder_D_stat.R")
source("./analysis/10_outlier_function/goldfinder_catepillar_plot.R")

#               Alleles by ST and environment ####
source("./analysis/10_outlier_function/ags_alleles_by_ST.R")
source("./analysis/10_outlier_function/ags_alleles_by_env.R")

#               Function and ecology ####
source("./analysis/10_outlier_function/cog_enrichment_fisher.R")
source("./analysis/10_outlier_function/plot_outliers_by_COG.R")
source("./analysis/10_outlier_function/tajimas_d.R")
source("./analysis/10_outlier_function/ecological_links_v2.R")
# source("./analysis/10_outlier_function/ecological_links.R")

#               Supplementary tables ####
source("./analysis/10_outlier_function/annotation_audit_supp_table.R")
source("./analysis/10_outlier_function/outlier_supp_table.R")
source("./analysis/10_outlier_function/outlier_coloured_xlxs_table.R")

# 11. piN and segregating sites ####
source("./analysis/11_piN_estimates_seg_sites/obs_ag_vals.R")

# 12. Gene loss ####
source("./analysis/12_gene_loss/ag_absence_from_core_blocks.R")
source("./analysis/12_gene_loss/fis_fus_loss_of_function.R")
source("./analysis/12_gene_loss/lof_corrected_k.R")
source("./analysis/12_gene_loss/mges_vs_lofs_pseudogenes.R")

# Manuscript figures ####
source("./analysis/ms_figures/pangenome.R")
source("./analysis/ms_figures/filtering_HGT.R")
source("./analysis/ms_figures/dist_seg_sites_vs_neutral.R")
source("./analysis/ms_figures/allelic_diversity.R")
source("./analysis/ms_figures/compare_synteny_blocks.R")

#               Supplementary figures ####
source("./analysis/ms_figures/interpolation_supp.R")
source("./analysis/ms_figures/gambins_plot_parsimony_supp.R")
source("./analysis/ms_figures/goldfinder_ms_supp_picute.R")
source("./analysis/ms_figures/goldfinder_cluster_sides_supp.R")
source("./analysis/ms_figures/allelic_diversity_length_resid.R")
source("./analysis/11_piN_estimates_seg_sites/piN_H_piS.R")      # needs ag_allele_stats.csv
source("./analysis/11_piN_estimates_seg_sites/piN_H_piS_resid.R")
