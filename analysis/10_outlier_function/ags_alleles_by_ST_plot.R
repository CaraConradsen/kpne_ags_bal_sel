
# Allele frequencies by ST, for any accessory gene
#
# Sourced for its functions: it fixes no gene and draws nothing on source.
#   gene_div()       Nei's gene diversity from a vector of allele counts
#   collapse_st()    allele x ST counts for one gene, rare STs pooled
#   plot_allele_st() stacked barplot of allele frequency within each ST
#
# Counts are read from allele_counts_by_ST.csv (ags_alleles_by_ST.R), which
# translates every set 1 AG and tabulates peptide alleles against ST.

if (!exists("allele_dt")) {
  allele_dt <- fread(paste0(outdir_dat, "/allele_counts_by_ST.csv"))
}

# Nei's gene diversity ----------------------------------------------------
# H = (n / (n - 1)) * (1 - sum(p_i^2)), in count form (Nei 1987, eq. 8.4).
# The probability that two copies drawn without replacement differ.

gene_div <- function(n) {
  n <- n[n > 0]
  N <- sum(n)
  if (N < 2) return(NA_real_)
  (N^2 - sum(n^2)) / (N * (N - 1))
}

# Allele x ST counts ------------------------------------------------------
# min_n = 2 pools only the STs holding a single carrier of the gene.

collapse_st <- function(g_fam, min_n = 2, merge_lv = FALSE) {

  tab <- allele_dt[gene_family == g_fam]
  if (!nrow(tab)) stop("no allele counts for ", g_fam)

  # named explicitly, so that any column a caller has added to allele_dt is
  # not melted as though it were an ST
  st_v <- grep("^ST", names(tab), value = TRUE)

  long <- melt(tab, id.vars = "allele_name", measure.vars = st_v,
               variable.name = "ST", value.name = "n")

  long[, ST := as.character(ST)]
  if (merge_lv) long[, ST := sub("-[0-9]+LV$", "", ST)]   # merge single-locus variants

  long <- long[, .(n = sum(n)), by = .(allele_name, ST)][n > 0]

  tot  <- long[, .(N = sum(n)), by = ST][order(-N)]
  keep <- tot[N >= min_n, ST]

  long[, ST_grp := fifelse(ST %chin% keep, ST, "other")]

  out <- long[, .(n = sum(n)), by = .(allele_name, ST_grp)]

  lev <- c(tot[ST %chin% keep][order(-N), ST],
           if (any(long$ST_grp == "other")) "other")

  out[, ST_grp := factor(ST_grp, levels = lev)]

  setattr(out, "n_other_st", tot[!ST %chin% keep, .N])
  out[]
}

# Plot --------------------------------------------------------------------
# Bar width is proportional to sqrt(carriers), so the eye is not drawn to
# the allele composition of an ST sampled once or twice.

# all but the ith piece replaced by a phantom of itself, so that coloured
# fragments of one plotmath string stay in register
mask_parts <- function(parts, i) {
  out <- NULL
  for (j in seq_along(parts)) {
    pj  <- if (j == i) parts[[j]] else bquote(phantom(.(parts[[j]])))
    out <- if (is.null(out)) pj else bquote(.(out) * .(pj))
  }
  out
}

plot_allele_st <- function(g_fam, gname = g_fam, min_n = 2, seedy = 21,
                           n_top = 3, cex_hdr = 0.72, srt_st = 45,
                           cex_st = 0.83, st_scale = NULL,
                           top_cols = c("#0A93B1", "#F5A49B", "#0B2A5B")) {

  long <- collapse_st(g_fam, min_n = min_n)

  M <- as.matrix(dcast(long, allele_name ~ ST_grp, value.var = "n", fill = 0),
                 rownames = "allele_name")

  # alleles ordered by overall frequency, so that colour tracks rank
  M <- M[order(rowSums(M), decreasing = TRUE), , drop = FALSE]

  n_all    <- rowSums(M)
  n_per_st <- colSums(M)
  nb       <- length(n_per_st)
  k        <- sum(M)

  Mp <- sweep(M, 2, n_per_st, "/")

  pal <- c(hcl.colors(40, "Batlow"),
           hcl.colors(40, "Mako"))

  # the three commonest alleles take fixed colours in every gene, so that p1,
  # p2 and p3 read the same across panels; the rest are drawn from pal
  n_rest <- max(0, nrow(M) - length(top_cols))
  set.seed(seedy)
  cols <- c(top_cols, sample(pal, n_rest, replace = n_rest > length(pal)))
  cols <- cols[seq_len(nrow(M))]

  wid <- sqrt(n_per_st) / max(sqrt(n_per_st))
  sp  <- 0.18          # gap between bars, as a fraction of the mean bar width

  if (!is.null(st_scale)) {
    # shared scale from st_scale_for(): widths in sqrt(carriers), one absolute
    # gap and one x range, so a bar of a given width means the same number of
    # carriers in every panel and short panels are padded white on the right
    wid <- sqrt(n_per_st)
    bp  <- barplot(Mp, col = cols, border = NA,
                   width = wid, space = st_scale$gap / mean(wid),
                   xlim = c(0, st_scale$x_max),
                   ylim = c(0, 1), yaxt = "n", names.arg = rep("", nb))
  } else if (nb < 6) {
    # no border: in the "other" bar many alleles are a single genome, and a
    # white keyline is thicker than the stratum it outlines, so the rare
    # alleles are drawn away
    bp <- barplot(Mp, col = cols, border = NA,
                  width = wid, space = sp,
                  xlim = c(0, (sum(wid) + nb * sp * mean(wid)) * 2),
                  ylim = c(0, 1), yaxt = "n", names.arg = rep("", nb))
  } else {
    bp <- barplot(Mp, col = cols, border = NA, width = wid,
                  space = sp, ylim = c(0, 1), yaxt = "n",
                  names.arg = rep("", nb))
  }

  axis(2, at = c(0, .5, 1), las = 1)
  mtext("allele frequency", 2, line = 2.3, cex = 0.83)
  text(bp, -0.045, colnames(Mp), srt = srt_st, adj = 1, xpd = NA, cex = cex_st)
  text(bp, 1.085, n_per_st, cex = 0.72, col = "grey35", xpd = NA)

  # Header: name, then pangenome frequency, allele count and H, then the
  # frequency of the n_top major alleles in the colour of the allele each
  # refers to.
  # the gene symbol is italic, the product description that follows it is not,
  # so the label is split on the first comma
  sym  <- sub(",.*$", "", gname)
  rest <- sub("^[^,]*,[ ]*", "", gname)
  mtext(if (identical(sym, gname)) bquote(bold(.(gname)))
        else bquote(bolditalic(.(paste0(sym, ","))) * bold(.(paste0(" ", rest)))),
        3, line = 1.95, adj = 0, cex = cex_hdr + 0.03)

  n_top <- min(n_top, nrow(M))
  p_n   <- sprintf("%1.2f", n_all[seq_len(n_top)] / k)

  pre <- bquote("pan. freq =" ~ .(k) ~ "  |  " ~ .(nrow(M)) ~ "alleles  |  " ~
                  italic(H) ~ "=" ~ .(sprintf("%.2f", gene_div(n_all))) ~ "  |  ")

  parts <- c(list(pre),
             lapply(seq_len(n_top), function(i)
               bquote(italic(p)[.(i)] ~ "=" ~ .(p_n[i]) *
                        .(if (i < n_top) ",  " else ""))))

  cols_hdr <- c("grey35", cols[seq_len(n_top)])

  for (i in seq_along(parts)) {
    mtext(mask_parts(parts, i), 3, line = 0.85, adj = 0,
          cex = cex_hdr, col = cols_hdr[i])
  }

  invisible(list(bp = bp, M = M, cols = cols, H = gene_div(n_all)))
}

# Shared bar scale --------------------------------------------------------
# One width scale (sqrt carriers), one absolute gap and one x range for a set
# of panels, taken from the panel with the widest row of bars. Pass the result
# to plot_allele_st(st_scale = ). Panels must be drawn at equal plot widths.

st_scale_for <- function(genes, min_n = 2, sp = 0.18) {

  # carriers per ST group, gene by gene, with rare STs pooled as in the plot
  n_st <- lapply(genes, function(g)
    collapse_st(g, min_n = min_n)[, .(N = sum(n)), by = ST_grp]$N)

  # gap as sp of the mean bar width in the panel with the most bars
  ref <- n_st[[which.max(lengths(n_st))]]
  gap <- sp * mean(sqrt(ref))

  # extent of each row of bars, as barplot lays it out
  ext <- vapply(n_st, function(n) sum(sqrt(n)) + length(n) * gap, numeric(1))

  list(gap = gap, x_max = max(ext))
}
