
# Supplementary figure: selection within co-occurrence clusters ----------
#   a  clusters confined to a single syntenic locus
#   b  clusters whose members sit at multiple loci
#   c  example cluster recovered by the simultaneous score
#   d  example cluster recovered by the subsequent score

# heatmap() uses layout(), so c and d are written to png and read back in

clst_sim <- "72"       # simultaneous score only, 8 genes, 1 outlier (tdh)
clst_sub <- "174"      # subsequent score only, 4 genes, all four outliers

heat_dir <- paste0(outdir_fig, "/clusters_heatmaps")
if (!dir.exists(heat_dir)) dir.create(heat_dir, recursive = TRUE)

# Panels a and b ----------------------------------------------------------

make_fig <- FALSE
highlight_clusters <- c(clst_sim, clst_sub)   # bolded in panel a
source("./analysis/10_outlier_function/goldfinder_catepillar_plot.R")

# Panels c and d ----------------------------------------------------------

heat_breaks <- c(-1.5, -0.75, -0.25, 0.25, 0.75, 1.5, 2.5)
heat_cols   <- c("#F26C2A", "#F9A876", "white", "#4DB3FF", "#1A7ACC", "grey70")
out_grp_cols <- setNames(heat_cols, c(-1, -0.5, 0, 0.5, 1, 2))

gene_pvals_h <- fread(paste0(outdir_dat, "/gene_pvals_fdr.csv"),
                      select = c("gene_family", "seg_sites", "expected_S", "p_bh"))

gene_pvals_h[, sel_type := fifelse(seg_sites > expected_S, "balancing",
                                   "directional")]

gene_pvals_h[, heat_val := fcase(
  sel_type == "balancing"   & p_bh <= q_cut,  1,
  sel_type == "balancing"   & p_bh >  q_cut,  0.5,
  sel_type == "directional" & p_bh <= q_cut, -1,
  sel_type == "directional" & p_bh >  q_cut, -0.5,
  default = 2)]

sim_clus_dt <- fread(paste0(outdir_dat, "/simul_clust_fams.csv"))
sub_clus_dt <- fread(paste0(outdir_dat, "/sub_clust_fams.csv"))

pan_anno_h <- fread(paste0(outdir_dat, "/pangenome_anno.csv"),
                    select = c("geno_id", "gene_family"))

# presence/absence painted with the current heat_val
cluster_pa <- function(genes, tips) {

  d <- pan_anno_h[gene_family %chin% genes]

  m <- dcast(d, geno_id ~ gene_family, fun.aggregate = length,
             value.var = "gene_family")

  m <- m[data.table(geno_id = tips), on = .(geno_id)]      # pad absent genomes

  for (g in genes) {
    if (!g %chin% names(m)) m[, (g) := 0L]
    hv <- gene_pvals_h[gene_family == g, heat_val]
    if (!length(hv)) hv <- 2                               # no neutrality test
    v <- as.double(m[[g]]); v[is.na(v)] <- 0
    m[, (g) := fifelse(v > 0, hv, 0)]
  }

  m[, c("geno_id", genes), with = FALSE]
}

# Tree as a dendrogram ----------------------------------------------------
# log-compressed branch lengths

tree <- read.tree(
  "./input_data/bootstrapped_pangraph_gubbins/boot_gub_pang_100.final_tree.tre")

if (!is.rooted(tree)) {
  tree <- root(tree, outgroup = tree$tip.label[1], resolve.root = TRUE)
}

tree$edge.length <- log1p(tree$edge.length)

dend <- as.dendrogram(as.hclust(phytools::force.ultrametric(tree)))

# One cluster heatmap -----------------------------------------------------

plot_gene_heatmap <- function(clst_id, dend, gene_pvals, tree) {

  temp_clst_dt <- clean_coin_ags[as.character(clust_id) == as.character(clst_id)]

  # the strongest outlier in the cluster carries the branch colouring
  focal_out_ag <- temp_clst_dt[p_bh == min(p_bh, na.rm = TRUE), gene_family][1]
  focal_ag_col <- gene_pvals[gene_family == focal_out_ag, heat_val]

  present <- pan_anno_h[gene_family == focal_out_ag, geno_id]

  dend %>% set("by_labels_branches_col",
               value     = present,
               TF_values = c(out_grp_cols[[as.character(focal_ag_col)]], Inf)) -> dend_col

  # order: simultaneous members, rest of their cluster, subsequent members
  sim_ags <- if (nrow(temp_clst_dt[score == "simultaneous"]) > 0) {
    temp_clst_dt[score == "simultaneous"][order(p_bh), gene_family]
  } else NULL

  sim_clus_num <- if (length(sim_ags)) {
    unique(sim_clus_dt[gene_family %chin% sim_ags, assoc_cluster])
  } else NULL

  othr_sim_ags <- if (length(sim_clus_num)) {
    setdiff(sim_clus_dt[as.character(assoc_cluster) %chin%
                          as.character(sim_clus_num), gene_family], sim_ags)
  } else NULL

  sub_ags <- if (nrow(temp_clst_dt[score != "simultaneous"]) > 0) {
    temp_clst_dt[score != "simultaneous"][order(p_bh), gene_family]
  } else NULL

  sub_clus_num <- if (length(sub_ags)) {
    unique(sub_clus_dt[gene_family %chin% sub_ags, assoc_cluster])
  } else NULL

  othr_sub_ags <- if (length(sub_clus_num)) {
    setdiff(sub_clus_dt[as.character(assoc_cluster) %chin%
                          as.character(sub_clus_num), gene_family], sub_ags)
  } else NULL

  temp_coin_genes <- unique(c(sim_ags, othr_sim_ags,
                              setdiff(sub_ags, c(sim_ags, othr_sim_ags)),
                              setdiff(othr_sub_ags, c(sim_ags, othr_sim_ags))))

  temp_coin_genes <- intersect(temp_coin_genes, pan_anno_h$gene_family)

  temp_mat <- cluster_pa(temp_coin_genes, tree$tip.label)
  temp_mat[, geno_id := factor(geno_id, levels = tree$tip.label)]
  setorder(temp_mat, geno_id)

  mat <- as.matrix(temp_mat[, -1])
  row.names(mat) <- temp_mat$geno_id

  heatmap(mat, Colv = NA, Rowv = dend_col, scale = "none", labRow = NA,
          col = heat_cols, cexCol = 1, margins = c(4, 2), breaks = heat_breaks,
          main = "")
}

# rendered at the aspect ratio of its panel
write_heatmap <- function(clst_id) {
  f <- paste0(heat_dir, "/cluster_", clst_id, ".png")
  png(f, width = 8, height = 4.6, units = "in", res = 300, pointsize = 15,
      bg = "white")
  plot_gene_heatmap(clst_id, dend, gene_pvals_h, tree)
  dev.off()
  f
}

heat_sim <- write_heatmap(clst_sim)
heat_sub <- write_heatmap(clst_sub)

stopifnot(file.exists(heat_sim), file.exists(heat_sub))

# one raster panel, scaled to fit without distorting the aspect ratio
draw_panel_png <- function(path, tag) {
  img <- readPNG(path)
  par(mar = c(0, 0, 1.6, 0), xaxs = "i", yaxs = "i")
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  d      <- dim(img)
  ar_img <- d[1] / d[2]
  pin    <- par("pin")
  ar_reg <- pin[2] / pin[1]
  if (ar_img > ar_reg) { h <- 1; w <- ar_reg / ar_img } else { w <- 1; h <- ar_img / ar_reg }
  rasterImage(img, (1 - w) / 2, (1 - h) / 2, (1 + w) / 2, (1 + h) / 2)
  mtext(tag, side = 3, adj = 0, font = 2, cex = 0.95, line = 0.2,
        at = grconvertX(0.01, "nfc", "user"), xpd = NA)
}

# Compose -----------------------------------------------------------------

draw_goldfinder_sides_supp <- function(){

split.screen(rbind(c(0,   0.5, 0.24, 1),
                   c(0.5, 1,   0.24, 1),
                   c(0,   0.5, 0,    0.24),
                   c(0.5, 1,   0,    0.24)))

screen(1)
draw_panel(syn_cnt, sprintf("a  Single syntenic locus (n = %d)", nrow(syn_cnt)))
legend(x = xmin - pad, y = nmax + 2 * grp_gap + 6.4, horiz = TRUE, bty = "n",
       cex = 0.66, fill = c(fire, "grey78", sky), border = "white",
       legend = c("Reduced diversity", "Not significant", "Excess diversity"),
       xpd = NA)
close.screen(1)

screen(2)
draw_panel(non_cnt, sprintf("b  Multiple loci (n = %d)", nrow(non_cnt)))
close.screen(2)

screen(3)
draw_panel_png(heat_sim, paste0("c  Simultaneous, cluster ", clst_sim))
close.screen(3)

screen(4)
draw_panel_png(heat_sub, paste0("d  Subsequent, cluster ", clst_sub))
close.screen(4)

close.screen(all.screens = TRUE)

}

#PNG

png(paste0(outdir_fig, "/ms_png/goldfinder_cluster_sides_supp.png"),
    width = 32, height = 31, units = "cm", res = 300, pointsize = 12,
    type = "cairo")

draw_goldfinder_sides_supp(); dev.off()

#PDF

cairo_pdf(paste0(outdir_fig, "/ms_pdf/goldfinder_cluster_sides_supp.pdf"),
          width = 32 / 2.54, height = 31 / 2.54,
          pointsize = 12, family = "Arial")

draw_goldfinder_sides_supp(); dev.off()

#EPS

cairo_ps(paste0(outdir_fig, "/ms_eps/goldfinder_cluster_sides_supp.eps"),
         width = 32 / 2.54, height = 31 / 2.54,
         pointsize = 12, family = "Arial")

draw_goldfinder_sides_supp(); dev.off()
