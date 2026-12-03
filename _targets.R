# ########################################################## ####
# Selection on AG in KLEBSIELLA: targets pipeline              ####
# Author:    Cara Conradsen                                  ####
# ########################################################## ####

# Script purpose ####
# Tracks each analysis script and the files it reads and writes, so that
# targets::tar_make() only reruns the steps whose scripts or inputs changed.
# targets::tar_visnetwork() shows the pipeline; the README diagram is written
# by analysis/00_workflow_diagram/workflow_diagram.R.
#
# Steps marked ext_ run outside R (WSL, msprime, HPC) or are curated files;
# their outputs are tracked but not rebuilt here.

# Set-up ####
library(targets)

tar_source("./analysis/general")    # load_packages(), packages, COG_dt

tar_option_set(packages = packages)

outdir_fig  <- "./output/figures"
outdir_dat  <- "./output/data"
outdir_xlsx <- "./output/results_xlsx"

# create output directories
for (d in c(outdir_dat, outdir_xlsx, file.path(outdir_fig, c("ms_png", "ms_pdf", "ms_eps")))) {
  if (file.exists(d)==FALSE) dir.create(d, recursive = TRUE)
}

num_cores <- parallel::detectCores() - 2

# run a script in its own environment and return the files it writes;
# scripts it sources run in the same environment
run_step <- function(script, ..., out) {
  data.table::setDTthreads(threads = num_cores)
  env <- new.env()
  env$source <- function(file, ...) base::source(file, local = env)
  base::source(script[1], local = env)
  graphics.off()
  if (length(out)) out else script[1]
}

# two targets per step: the script(s) and the files the step writes
tar_step <- function(name, script, out = character(0), deps = character(0)) {
  scr <- paste0(name, "_script")
  list(
    tar_target_raw(scr, as.call(c(as.symbol("c"), as.list(script))),
                   format = "file"),
    tar_target_raw(name,
                   as.call(c(as.symbol("run_step"),
                             lapply(c(scr, deps), as.symbol),
                             list(out = out))),
                   format = "file")
  )
}

# files made outside the pipeline
tar_external <- function(name, files) {
  tar_target_raw(name, as.call(c(as.symbol("c"), as.list(files))),
                 format = "file")
}

dat_f <- function(...) file.path(outdir_dat, c(...))
fig_f <- function(...) file.path(outdir_fig, "ms_png", c(...))
an_f  <- function(...) file.path("./analysis", c(...))

# Pipeline ####
list(

  #               External inputs ####
  tar_external("ext_spark_meta", "../SpARK data/spark_metadata.csv"),
  tar_external("ext_mash", "./input_data/kpne_412_chr_fasta/mash_dist.tsv"),
  tar_external("ext_pirate",
               c("./input_data/PIRATE_260_hybrid_chr_hps0.6_out/PIRATE.gene_families.ordered.tsv",
                 "./input_data/PIRATE_260_hybrid_chr_hps0.6_out/representative_sequences.faa")),
  tar_external("ext_eggnog",
               c("./input_data/eggnog/klebsiella_eggnog.emapper.annotations",
                 "./input_data/cog-24.mapping.tab")),
  tar_external("ext_mge",
               c("./input_data/icefinder_results", "./input_data/integron_finder_results",
                 "./input_data/kpne_hybrid_isescan", "./input_data/phastest_results",
                 "./input_data/kaptive/o_antigen_results.json")),
  tar_external("ext_trees",
               c("./input_data/bootstrapped_pangraph_gubbins/boot_gub_pang_100.final_tree.tre",
                 "./input_data/bootstrapped_pangraph_gubbins/boot_gub_pang_100.final_bootstrapped_tree.tre",
                 "./input_data/goldfinder/pang_gub_tree.newick")),
  tar_external("ext_goldfinder",
               c("./input_data/goldfinder/simul_output", "./input_data/goldfinder/sub_output")),

  # 05_pangraph/pangraph.R and python/find_msu.py, pangraph run in WSL
  tar_external("ext_pangraph",
               c("./input_data/pangraph/MSU_mergers.json",
                 dat_f("msu_paths_dt.csv", "path_dt.csv", "nodes_dt.csv"))),

  # 08_msprime_sim_alpha_theta and python/, msprime run in WSL
  tar_external("ext_msprime",
               dat_f("alpha_hat.csv", "alpha_theta_curve.csv",
                     "theta_hat.csv", "theta_pi_curve.csv")),

  # python/simulate_genealogies_msprime.py and
  # 09_emprical_vs_neutral_dist/neutral_expectation_hpc.R, run on the HPC
  tar_external("ext_hpc",
               dat_f("prod_ag_Ls_2.89", "ci_summary_expanding_pop.csv")),

  # curated
  tar_external("ext_focal_outlier_ags", dat_f("focal_outlier_ags.csv")),

  # 2. Remove clones ####
  tar_step("s02_remove_clones", an_f("02_remove_clones/id_and_rm_clones.R"),
           out  = "./input_data/kpne_260_chr_fna",
           deps = c("ext_mash", "ext_spark_meta")),

  # 4. Assemble datasets ####
  tar_step("s04_eggnog_faa", an_f("04_assemblying_datasets/clean_faa_rep_eggnog.R"),
           out  = "./input_data/eggnog/klebsiella_proteins.faa",
           deps = "ext_pirate"),

  # msu_regions_anchored.csv (step 5) is also read here; not declared, as it
  # would make a cycle with s05_backbone
  tar_step("s04_pangenome_annotation",
           an_f("04_assemblying_datasets/pangenome_full_annotation.R"),
           out  = dat_f("all_pirate_anno_full_intact_fis_fus.csv", "all_pirate_anno_cogs.csv",
                        "pangenome_anno.csv", "all_pirate_anno_full.csv"),
           deps = c("ext_pirate", "ext_eggnog", "ext_mge", "ext_spark_meta")),

  # 5. Pangraph synteny ####
  tar_step("s05_backbone", an_f("05_pangraph/find_backbone_pairs_regions.R"),
           out  = dat_f("msu_regions_anchored.csv"),
           deps = c("s04_pangenome_annotation", "ext_pangraph")),

  # 6. piS and segregating sites ####
  tar_step("s06_core_theta", an_f("06_piS_estimates_seg_sites/core_theta.R"),
           out  = c(dat_f("core_aln_sites.csv", "core_theta_dt.csv", "core_mut_rate.csv"),
                    fig_f("2Nmu_estimators.png")),
           deps = "s04_pangenome_annotation"),

  tar_step("s06_ag_piS", an_f("06_piS_estimates_seg_sites/obs_ag_vals.R"),
           out  = dat_f("ag_aln_sites.csv", "piS_3IQR_outliers.csv", "ag_age_S_dt.csv"),
           deps = "s04_pangenome_annotation"),

  # 7. HGT, synteny and AG sets ####
  tar_step("s07_ag_sets", an_f("07_hgt_synteny_ag_sets/stepwise_filtering_all_genes.R"),
           out  = dat_f("pre_filter_ags.csv", "set_1_names.csv", "step_summary.csv"),
           deps = c("s04_pangenome_annotation", "s06_ag_piS")),

  tar_step("s07_syn_sites", an_f("07_hgt_synteny_ag_sets/get_ag_num_syn_sites.R"),
           out  = dat_f("syntenic_ag_syn_sites.txt"),
           deps = c("s06_ag_piS", "s07_ag_sets")),

  # 9. Empirical vs neutral distribution ####
  # constant-size genealogies for Fig. S3, ~3.5 h
  tar_step("s09_sim_genealogies", an_f("09_emprical_vs_neutral_dist/simulate_genealogies_rcoal.R"),
           out  = dat_f("neutral_sim_260_ntree_1000000.csv")),

  tar_step("s09_convergence", an_f("09_emprical_vs_neutral_dist/convergence_diagnostic.R"),
           out  = fig_f("variance_of_subtree_variance.png"),
           deps = "s09_sim_genealogies"),

  tar_step("s09_fdr", an_f("09_emprical_vs_neutral_dist/fdr_correction.R"),
           out  = dat_f("gene_pvals_fdr.csv"),
           deps = c("s06_ag_piS", "s07_ag_sets", "s07_syn_sites", "ext_hpc")),

  tar_step("s09_generations", an_f("09_emprical_vs_neutral_dist/back_of_the_env_generations.R"),
           deps = "s09_fdr"),

  # 10. Outlier function ####
  tar_step("s10_goldfinder", an_f("10_outlier_function/goldfinder.R"),
           out  = dat_f("goldfinder_clusters_long.csv", "simul_clust_fams.csv",
                        "sub_clust_fams.csv", "clean_coin_ags.csv",
                        "fexact_coincident_genes.csv"),
           deps = c("s04_pangenome_annotation", "s07_ag_sets", "s09_fdr", "ext_goldfinder")),

  tar_step("s10_alleles_ST", an_f("10_outlier_function/ags_alleles_by_ST.R"),
           out  = dat_f("allele_counts_by_ST.csv"),
           deps = c("s04_pangenome_annotation", "s07_ag_sets")),

  tar_step("s10_cog_fisher", an_f("10_outlier_function/cog_enrichment_fisher.R"),
           out  = dat_f("cog_fisher_outliers.csv"),
           deps = c("s04_pangenome_annotation", "s07_ag_sets", "s09_fdr")),

  # Cramer's V between source and hospital association
  tar_step("s10_ecology_cramer", an_f("10_outlier_function/ecological_links.R"),
           deps = c("s04_pangenome_annotation", "s09_fdr", "ext_trees", "ext_spark_meta")),

  tar_step("s10_ecology", an_f("10_outlier_function/ecological_links_v2.R"),
           deps = c("s04_pangenome_annotation", "s09_fdr", "s10_goldfinder",
                    "ext_trees", "ext_spark_meta")),

  # Supplementary Table 1
  tar_step("s10_outlier_table", an_f("10_outlier_function/outlier_coloured_xlxs_table.R"),
           out  = file.path(outdir_xlsx, "outliers_ag.xlsx"),
           deps = c("s04_pangenome_annotation", "s05_backbone", "s09_fdr", "s10_goldfinder")),

  # Main figures ####
  tar_step("fig1_filtering_HGT",
           an_f("ms_figures/filtering_HGT.R", "ms_figures/synteny_schematic.R",
                "07_hgt_synteny_ag_sets/barplot_ag_filtering.R"),
           out  = fig_f("filtering_plot.png"),
           deps = c("s04_pangenome_annotation", "s06_ag_piS", "s07_ag_sets")),

  tar_step("fig2_dist_vs_neutral",
           an_f("ms_figures/dist_seg_sites_vs_neutral.R",
                "09_emprical_vs_neutral_dist/plot_alpha_effect.R",
                "09_emprical_vs_neutral_dist/plot_seg_sites_per_site.R"),
           out  = fig_f("dist_seg_sites_vs_neutral.png"),
           deps = c("s06_ag_piS", "s07_ag_sets", "s09_fdr", "ext_hpc", "ext_focal_outlier_ags")),

  tar_step("fig3_cog", an_f("10_outlier_function/plot_outliers_by_COG.R"),
           out  = fig_f("piS_theta_cog_by_ag_type_set_1.png"),
           deps = c("s04_pangenome_annotation", "s09_fdr", "s10_cog_fisher")),

  tar_step("fig4_allelic_diversity",
           an_f("ms_figures/allelic_diversity.R", "10_outlier_function/ags_alleles_by_ST_plot.R"),
           out  = c(dat_f("ag_allele_stats.csv"), fig_f("allelic_diversity.png")),
           deps = c("s09_fdr", "s10_alleles_ST", "ext_focal_outlier_ags")),

  # Supplementary figures ####
  tar_step("figS1_pangenome",
           an_f("ms_figures/pangenome.R", "04_assemblying_datasets/plot_st_by_environment.R"),
           out  = fig_f("core_pangenome_stats.png"),
           deps = c("s04_pangenome_annotation", "ext_trees", "ext_spark_meta")),

  # Fig. S2 is drawn by pangraph.R (ext_pangraph)
  # Fig. S3 is s09_convergence

  tar_step("figS4_interpolation",
           an_f("ms_figures/interpolation_supp.R",
                "08_msprime_sim_alpha_theta/plot_alpha_interprolation.R",
                "08_msprime_sim_alpha_theta/plot_theta_interpolation.R"),
           out  = fig_f("interpolation_alpha_&_theta.png"),
           deps = "ext_msprime"),

  tar_step("figS5_detection_power", an_f("ms_figures/detection_power.R"),
           out  = fig_f("deficit_detectability_range.png"),
           deps = c("s09_fdr", "s07_ag_sets", "ext_msprime")),

  tar_step("figS6_goldfinder_clusters",
           an_f("ms_figures/goldfinder_cluster_sides_supp.R",
                "10_outlier_function/goldfinder_catepillar_plot.R"),
           out  = c(dat_f("goldfinder_cluster_side_counts.csv"),
                    fig_f("goldfinder_cluster_sides_supp.png")),
           deps = c("s04_pangenome_annotation", "s09_fdr", "s10_goldfinder", "ext_trees")),

  tar_step("figS7_length_resid", an_f("ms_figures/allelic_diversity_length_resid.R"),
           out  = c(dat_f("allelic_diversity_length_resid.csv"),
                    fig_f("allelic_diversity_length_resid.png")),
           deps = c("s09_fdr", "fig4_allelic_diversity"))
)
