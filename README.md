# Evidence of widespread balancing selection in a bacterial pangenome
[Cara Conradsen](https://experts.exeter.ac.uk/45066-cara-conradsen), [Edward Feil](https://researchportal.bath.ac.uk/en/persons/edward-feil/), [Sion Bayliss](https://www.bristol.ac.uk/people/person/Sion-Bayliss-a9e05bce-3d6b-421f-a11e-ae2a1f0204f5/)([Github](https://github.com/SionBayliss)), [Adam Eyre-Walker](https://profiles.sussex.ac.uk/p34777-adam-eyre-walker), [Michiel Vos](https://experts.exeter.ac.uk/20530-michiel-vos)

## Associated Preprint

This repository contains the code and analysis scripts for the manuscript:

> **Evidence of widespread balancing selection in a bacterial pangenome**  
> Conradsen, Cara and Feil, Edward and Bayliss, Sion and Eyre-Walker, Adam and Vos, Michiel  
> *bioRxiv* (2026) 
> DOI: [`10.64898/2026.11.28.769857`](https://www.biorxiv.org/content/10.64898/2026.11.28.769857v1) 



### Citation
If you use this code in your work, please cite our preprint:

```bibtex
@article {Conradsen2026.11.28.769857,
	author = {Conradsen, Cara and Feil, Edward and Bayliss, Sion and Eyre-Walker, Adam and Vos, Michiel},
	title = {Evidence of widespread balancing selection in a bacterial pangenome},
	elocation-id = {2026.11.28.769857},
	year = {2026},
	doi = {10.64898/2026.11.28.769857},
	publisher = {Cold Spring Harbor Laboratory},
	URL = {https://www.biorxiv.org/content/early/2026/11/28/2026.11.28.769857},
	eprint = {https://www.biorxiv.org/content/early/2026/11/28/2026.11.28.769857.full.pdf},
	journal = {bioRxiv}
}

```

## Workflow

### Methods

![Methods pipeline](analysis/00_workflow_diagram/methods_pipeline.svg)

**Pipeline to identify accessory genes ('AGs') under balancing selection in *Klebsiella pneumoniae*.** The diagram illustrates the computational pipeline used to identify, annotate, and analyse AGs across 412 hybrid genome assemblies (260 after removing clonal isolates), incorporating R, Linux, and Python programs (R-based steps indicated with `R:`, all others run from the command line). Major analysis stages are grouped and colour-coded as follows: databases used to identify mobile genetic elements, grey; pangenome construction, red; detection of syntenic accessory genes, green; phylogenetic tree reconstruction, yellow; removal of multiply introduced AGs, purple; establishment of neutral and empirical AG distributions, blue; and, functional analysis of outlier genes, orange.

### Code

Generated from `_targets.R` by `analysis/00_workflow_diagram/workflow_diagram.R`. Dashed boxes are inputs made outside R (WSL, HPC) or curated files. An interactive version is at [caraconradsen.github.io/kpne_ags](https://caraconradsen.github.io/kpne_ags/).

<!-- workflow start -->
```mermaid
flowchart LR
  classDef ext fill:#f2f2f2,stroke:#888,stroke-dasharray: 4 3
  classDef fig fill:#e8f1fb,stroke:#3FA9F5
  subgraph g_ext ["External inputs"]
    ext_eggnog["eggNOG-mapper, COG 2024"]
    ext_focal_outlier_ags["focal_outlier_ags.csv"]
    ext_goldfinder["Goldfinder"]
    ext_hpc["Neutral expectation (HPC)"]
    ext_mash["Mash distances"]
    ext_mge["MGE annotations"]
    ext_msprime["msprime (WSL)"]
    ext_pangraph["Pangraph (WSL)"]
    ext_pirate["PIRATE"]
    ext_spark_meta["SpARK metadata"]
    ext_trees["Gubbins trees"]
  end
  subgraph g_s02 ["2. Remove clones"]
    s02_remove_clones["id_and_rm_clones.R"]
  end
  subgraph g_s04 ["4. Assemble datasets"]
    s04_eggnog_faa["clean_faa_rep_eggnog.R"]
    s04_pangenome_annotation["pangenome_full_annotation.R"]
  end
  subgraph g_s05 ["5. Pangraph synteny"]
    s05_backbone["find_backbone_pairs_regions.R"]
  end
  subgraph g_s06 ["6. piS and segregating sites"]
    s06_ag_piS["obs_ag_vals.R"]
    s06_core_theta["core_theta.R"]
  end
  subgraph g_s07 ["7. HGT, synteny and AG sets"]
    s07_ag_sets["stepwise_filtering_all_genes.R"]
    s07_syn_sites["get_ag_num_syn_sites.R"]
  end
  subgraph g_s09 ["9. Empirical vs neutral"]
    s09_convergence["convergence_diagnostic.R"]
    s09_fdr["fdr_correction.R"]
    s09_generations["back_of_the_env_generations.R"]
    s09_sim_genealogies["simulate_genealogies_rcoal.R"]
  end
  subgraph g_s10 ["10. Outlier function"]
    s10_alleles_ST["ags_alleles_by_ST.R"]
    s10_cog_fisher["cog_enrichment_fisher.R"]
    s10_ecology["ecological_links_v2.R"]
    s10_ecology_cramer["ecological_links.R"]
    s10_goldfinder["goldfinder.R"]
    s10_outlier_table["outlier_coloured_xlxs_table.R"]
  end
  subgraph g_fig ["Main figures"]
    fig1_filtering_HGT["Fig. 1<br/>filtering_HGT.R"]
    fig2_dist_vs_neutral["Fig. 2<br/>dist_seg_sites_vs_neutral.R"]
    fig3_cog["Fig. 3<br/>plot_outliers_by_COG.R"]
    fig4_allelic_diversity["Fig. 4<br/>allelic_diversity.R"]
  end
  subgraph g_figS ["Supplementary figures"]
    figS1_pangenome["Fig. S1<br/>pangenome.R"]
    figS4_interpolation["Fig. S4<br/>interpolation_supp.R"]
    figS5_detection_power["Fig. S5<br/>detection_power.R"]
    figS6_goldfinder_clusters["Fig. S6<br/>goldfinder_cluster_sides_supp.R"]
    figS7_length_resid["Fig. S7<br/>allelic_diversity_length_resid.R"]
  end
  ext_eggnog --> s04_pangenome_annotation
  ext_focal_outlier_ags --> fig4_allelic_diversity
  ext_focal_outlier_ags --> fig2_dist_vs_neutral
  ext_goldfinder --> s10_goldfinder
  ext_hpc --> s09_fdr
  ext_hpc --> fig2_dist_vs_neutral
  ext_mash --> s02_remove_clones
  ext_mge --> s04_pangenome_annotation
  ext_msprime --> figS5_detection_power
  ext_msprime --> figS4_interpolation
  ext_pangraph --> s05_backbone
  ext_pirate --> s04_pangenome_annotation
  ext_pirate --> s04_eggnog_faa
  ext_spark_meta --> s10_ecology
  ext_spark_meta --> s02_remove_clones
  ext_spark_meta --> figS1_pangenome
  ext_spark_meta --> s04_pangenome_annotation
  ext_spark_meta --> s10_ecology_cramer
  ext_trees --> s10_ecology
  ext_trees --> figS1_pangenome
  ext_trees --> s10_ecology_cramer
  ext_trees --> figS6_goldfinder_clusters
  fig4_allelic_diversity --> figS7_length_resid
  s04_pangenome_annotation --> s10_ecology
  s04_pangenome_annotation --> s05_backbone
  s04_pangenome_annotation --> s10_outlier_table
  s04_pangenome_annotation --> s10_goldfinder
  s04_pangenome_annotation --> s06_core_theta
  s04_pangenome_annotation --> s06_ag_piS
  s04_pangenome_annotation --> figS1_pangenome
  s04_pangenome_annotation --> s10_ecology_cramer
  s04_pangenome_annotation --> s10_alleles_ST
  s04_pangenome_annotation --> fig3_cog
  s04_pangenome_annotation --> s07_ag_sets
  s04_pangenome_annotation --> s10_cog_fisher
  s04_pangenome_annotation --> figS6_goldfinder_clusters
  s04_pangenome_annotation --> fig1_filtering_HGT
  s05_backbone --> s10_outlier_table
  s06_ag_piS --> s09_fdr
  s06_ag_piS --> s07_syn_sites
  s06_ag_piS --> fig2_dist_vs_neutral
  s06_ag_piS --> s07_ag_sets
  s06_ag_piS --> fig1_filtering_HGT
  s07_ag_sets --> s10_goldfinder
  s07_ag_sets --> figS5_detection_power
  s07_ag_sets --> s09_fdr
  s07_ag_sets --> s07_syn_sites
  s07_ag_sets --> fig2_dist_vs_neutral
  s07_ag_sets --> s10_alleles_ST
  s07_ag_sets --> s10_cog_fisher
  s07_ag_sets --> fig1_filtering_HGT
  s07_syn_sites --> s09_fdr
  s09_fdr --> s10_ecology
  s09_fdr --> s10_outlier_table
  s09_fdr --> s10_goldfinder
  s09_fdr --> fig4_allelic_diversity
  s09_fdr --> figS5_detection_power
  s09_fdr --> fig2_dist_vs_neutral
  s09_fdr --> s10_ecology_cramer
  s09_fdr --> fig3_cog
  s09_fdr --> s09_generations
  s09_fdr --> s10_cog_fisher
  s09_fdr --> figS7_length_resid
  s09_fdr --> figS6_goldfinder_clusters
  s09_sim_genealogies --> s09_convergence
  s10_alleles_ST --> fig4_allelic_diversity
  s10_cog_fisher --> fig3_cog
  s10_goldfinder --> s10_ecology
  s10_goldfinder --> s10_outlier_table
  s10_goldfinder --> figS6_goldfinder_clusters
  class ext_eggnog,ext_focal_outlier_ags,ext_goldfinder,ext_hpc,ext_mash,ext_mge,ext_msprime,ext_pangraph,ext_pirate,ext_spark_meta,ext_trees ext
  class fig1_filtering_HGT,fig2_dist_vs_neutral,fig3_cog,fig4_allelic_diversity,figS1_pangenome,figS4_interpolation,figS5_detection_power,figS6_goldfinder_clusters,figS7_length_resid fig
```
<!-- workflow end -->
