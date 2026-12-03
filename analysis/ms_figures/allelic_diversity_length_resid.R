# Supplementary figure: H residualised on gene length. (a) the fit, (b) the
# residuals, (c) Fig. 4a redrawn with residual H in place of H.

span       <- 0.75     # loess span for the length fit
fit_within <- FALSE    # TRUE: residualise separately in cloud and shell
q_cut      <- 0.05

# Focal AGs, as in allelic_diversity.R. Labels use corrected gene names.
focal_dt <- data.table(
  gene_family = c("g004051", "g003783", "g001147", "g000322",
                  "g003390", "g003914",
                  "g003299", "g001254",
                  "g002556", "g001058",
                  "g002655", "g003239",
                  "g002664", "g002490",
                  "g003377", "g004320",
                  "g002126_1", "g015591", "g006452", "g003974"),
  short = c("wzm", "wzt", "glf", "wbbM", "vgrG", "tssA", "abiEi", "abiEii",
            "asr", "chrA", "acoA", "acoB", "phyH", "phyH2", "sorF", "sorC",
            "glpT", "rplR", "ttdA", "tdh"))

# Data ---------------------------------------------------------------------
# gene_length lives in gene_pvals_fdr.csv, H and the call in ag_allele_stats.csv

alle <- fread(paste0(outdir_dat, "/ag_allele_stats.csv"))
leng <- fread(paste0(outdir_dat, "/gene_pvals_fdr.csv"),
              select = c("gene_family", "gene_length"))

d <- leng[alle, on = .(gene_family)][!is.na(H) & !is.na(gene_length) & gene_length > 0]
# ag_allele_stats.csv already carries short and label columns; drop them so
# the markers in a and b are exactly focal_dt. c keeps hl_short, the
# trouble_children.csv set, so that it highlights the same genes as Fig. 4a.
d[, c("short", "label") := NULL]
d[focal_dt, on = .(gene_family), short := i.short]

# Residualise H on log gene length ------------------------------------------

if (fit_within) {
  d[, rH := residuals(loess(H ~ log(gene_length), span = span)), by = is_cloud]
} else {
  d[, rH := residuals(loess(H ~ log(gene_length), .SD, span = span))]
}

cat(sprintf("H vs log(length): rho = %.3f over %d AGs\n",
            cor(d$H, log(d$gene_length), method = "spearman"), nrow(d)))
cat(sprintf("length accounts for %.1f%% of the variance in H\n",
            100 * (1 - var(d$rH) / var(d$H))))

fwrite(d[, .(gene_family, short, hl_short, k, gene_length, s_per_site, pi_s,
             H, rH, call, is_cloud)],
       paste0(outdir_dat, "/allelic_diversity_length_resid.csv"))

# Figure --------------------------------------------------------------------

# Marker colours for the three named genes in a and b. Deliberately not the
# blue and orange of the call palette, which mean excess and deficit.
mk_col <- c(wzm = "#7F5BA8", wbbM = "#2E8B57", chrA = "#C45CA0")

# panel letter in the top margin, dx of the plot width left of the box, as in
# allelic_diversity.R
panel_tag <- function(tag, dx = 0.11, line = 0.3) {
  u <- par("usr")
  mtext(tag, side = 3, line = line, at = u[1] - diff(u[1:2]) * dx,
        adj = 0, font = 2, cex = 1.15, xpd = NA)
}

draw_allelic_diversity_resid <- function(){
  
  # Two columns placed with par(fig): a over b on the left, the three bands
  # of c stacked on the right. c takes the same width share and band layout
  # as Fig. 4a, so the two can be read side by side.
  par(cex = 1)
  
  x_split <- 0.56                   # share of the width given to a and b
  din     <- par("din")[2]          # device height, inches
  csi     <- par("csi")             # height of one margin line, inches
  
  mark <- d[gene_family %chin% c("g004051", "g000322", "g001058")]
  
  ## (a) H against gene length, with the loess that defines the residual ----
  
  par(fig = c(0, x_split, 0.5, 1), mar = c(4.2, 4.6, 3.0, 1.2), bty = "o")
  
  plot(d$gene_length / 3, d$H, log = "x", pch = 16, cex = 0.4, las = 1,
       col = adjustcolor("grey30", 0.28),
       xlab = "", ylab = "", ylim = c(0, 1.1))
  mtext("Protein length (aa)", side = 1, line = 2.4, cex = 0.95)
  mtext(expression("Protein allelic diversity (" * italic(H) * ")"),
        side = 2, line = 2.8, cex = 0.95)
  
  gg  <- exp(seq(log(min(d$gene_length)), log(max(d$gene_length)), length.out = 200))
  fit <- loess(H ~ log(gene_length), d, span = span)
  lines(gg / 3, predict(fit, newdata = data.frame(gene_length = gg)),
        col = "red", lwd = 2.5)
  
  points(mark$gene_length / 3, mark$H, pch = 21, cex = 1.3, lwd = 0.8,
         bg = mk_col[mark$short], col = "grey15")
  text(mark$gene_length / 3, mark$H, mark$short,
       pos = thigmophobe(log(mark$gene_length), mark$H), offset = 0.5,
       cex = 0.8, font = 3, col = mk_col[mark$short])
  
  panel_tag("a", dx = 0.13, line = 1.4)

  legend("topright", col = "red", lty = 1, legend = "loess fit", 
         bty = "n", lwd = 2.5)
  
  # rank correlation, top centre
  rho <- suppressWarnings(cor.test(d$H, log(d$gene_length), method = "spearman"))
  
  p_lab <- if (rho$p.value < 0.001) "< 0.001" else sprintf("= %.3f", rho$p.value)
  
  legend("top", bty = "n", cex = 0.8,
         legend = as.expression(bquote(rho ~ "=" ~ .(sprintf("%.2f", rho$estimate)) *
                                         "," ~ italic(P) ~ .(p_lab))))

  ## (b) the distribution of residuals ---------------------------------------
  
  par(fig = c(0, x_split, 0, 0.5), new = TRUE,
      mar = c(4.2, 4.6, 3.0, 1.2), bty = "o")
  
  hh <- hist(d$rH, breaks = 45, plot = FALSE)
  plot(hh, col = "grey85", border = NA, main = "", las = 1,
       xlab = "", ylab = "", ylim = c(0, max(hh$counts) * 1.26))
  abline(v = 0, lty = 3, col = "grey45")
  mtext(expression("Residual " * italic(H)),
        side = 1, line = 2.4, cex = 0.95)
  mtext("Number of accessory genes", side = 2, line = 2.8, cex = 0.95)
  
  # tick heights alternate: wbbM and chrA sit 0.04 apart
  setorder(mark, rH)
  ht <- c(0.72, 1.02)[1 + (seq_len(nrow(mark)) %% 2)]
  for (i in seq_len(nrow(mark))) {
    segments(mark$rH[i], 0, mark$rH[i], max(hh$counts) * ht[i],
             col = mk_col[mark$short[i]], lwd = 2)
    # a label sitting directly above a near neighbour's tick is pushed aside
    near <- any(abs(mark$rH[-i] - mark$rH[i]) < 0.08)
    text(mark$rH[i], max(hh$counts) * ht[i], mark$short[i],
         pos = if (!near) 3 else if (ht[i] < 1) 2 else 4,
         cex = 0.8, font = 3, col = mk_col[mark$short[i]], offset = 0.25)
  }
  
  panel_tag("b", dx = 0.13, line = 1.4)

  ## (c) residual H against synonymous diversity, by call ------------------

  # bottom and top margins (lines) of each band, top to bottom
  mar_c <- list(low  = c(0.4, 1.4),
                ns   = c(0.4, 0.4),
                high = c(3.4, 0.4))
  
  plot_h  <- (din - sum(unlist(mar_c)) * csi) / 3
  fig_h   <- vapply(mar_c, function(m) plot_h + sum(m) * csi, numeric(1)) / din
  fig_top <- pmin(1, 1 - cumsum(c(0, fig_h[-3])))
  fig_bot <- pmax(0, fig_top - fig_h)
  
  call_col <- c(high = "#3FA9F5", low = "#F26C2A", ns = "grey40")
  band_lab <- c(low = "Low outliers", ns = "Non-outlier", high = "High outlier")
  
  cex_k <- function(k, lo = 0.5, hi = 1.1) {
    lo + (hi - lo) * (sqrt(k) - sqrt(min(d$k))) /
      (sqrt(max(d$k)) - sqrt(min(d$k)))
  }
  
  # one x scale and one y scale for all three bands; headroom on y for the
  # band title, rho and the frequency key
  x_lim <- c(0, max(d[is.finite(pi_s), pi_s]) * 1.05)
  y_rng <- range(d$rH)
  y_lim <- c(y_rng[1], y_rng[2] + diff(y_rng) * 0.22)
  
  # Hand placed labels, as lab_fix in allelic_diversity.R, for clusters the
  # automatic rule cannot separate. lx, ly: label anchor in data units (NA
  # keeps the point); pos as in text(). Coordinates are residual H, so they
  # differ from Fig. 4a.
  lab_fix <- data.table(
    gene_family = c("g003299",                         # abiEi
                    "g003179", "g005162", "g005811",   # cas3, cas1, cas5
                    "g000322", "g001058", "g001147",   # wbbM, chrA, glf
                    "g004223", "g003783", "g005072",   # tssF, wzt, tssG
                    "g005291", "g006512"),             # casB, cas1
    lx  = c(NA,
            0.0130, 0.0135, 0.0135,
            0.0260, 0.0420, 0.0420,
            0.0260, 0.0400, NA,
            NA, NA),
    ly  = c(NA,
            0.520, 0.360, 0.250,
            0.600, 0.560, 0.330,
            0.170, 0.100, NA,
            NA, NA),
    pos = c(4,
            4, 4, 4,
            2, 4, 4,
            2, 4, 1,
            1, 1))
  
  for (j in seq_along(mar_c)) {
    
    ag <- names(mar_c)[j]
    
    par(fig = c(x_split, 1, fig_bot[j], fig_top[j]), new = TRUE,
        mar = c(mar_c[[ag]][1], 4, mar_c[[ag]][2], 0.6), bty = "o")
    
    # hl_short comes back from csv as "" rather than NA for unlabelled genes
    hl <- d[call == ag & !is.na(hl_short) & hl_short != ""]
    
    plot(NA, xlim = x_lim, ylim = y_lim,
         xaxt = "n", yaxt = "n", xlab = "", ylab = "")
    abline(h = 0, lty = 3, col = "grey60")
    
    # largest first, so that common genes do not hide behind rare ones
    setorder(d, -k)
    
    with(d[call == ag],
         points(pi_s, rH, pch = 16, cex = cex_k(k),
                col = adjustcolor(call_col[call], 0.30)))
    
    if (nrow(hl) > 0){
      # labels of crowded points alternate around the point, left to right,
      # as in Fig. 4a. Distances are taken on the shared scales, as drawn.
      setorder(hl, pi_s)
      xs <- hl$pi_s / diff(x_lim)
      ys <- hl$rH / diff(y_rng)
      dm <- as.matrix(dist(cbind(xs, ys))); diag(dm) <- Inf
      crowded <- apply(dm, 1, min) < 0.12
      lab_pos <- rep(4, nrow(hl))
      lab_pos[crowded] <- rep(c(4, 2, 3, 1), length.out = sum(crowded))
      lab_pos[lab_pos == 1 & hl$rH < y_rng[1] + diff(y_rng) * 0.08] <- 3   # off the axis
      lab_pos[lab_pos == 3 & hl$rH > y_rng[2] - diff(y_rng) * 0.04] <- 1   # and off the top
      
      hl[, `:=`(lx = pi_s, ly = rH, pos = lab_pos,
                off = 0.35 + 0.55 * cex_k(k))]
      
      # hand placed labels override the rule; moved labels get a leader line
      hl[lab_fix, on = .(gene_family),
         `:=`(lx = fcoalesce(i.lx, lx), ly = fcoalesce(i.ly, ly), pos = i.pos)]
      hl[, moved := lx != pi_s | ly != rH]
      hl[moved == TRUE, off := 0.15]
      
      # leaders first, so that the points sit on top of them
      with(hl[moved == TRUE],
           segments(pi_s, rH, lx, ly, col = "grey40", lwd = 0.5))
      
      with(hl,
           points(pi_s, rH, pch = 21, cex = cex_k(k) + 0.35,
                  bg = adjustcolor(call_col[call], 0.95),
                  col = "grey15", lwd = 0.7))
      
      text(hl$lx, hl$ly, hl$hl_short, pos = hl$pos, offset = hl$off,
           cex = 0.72, font = 3, xpd = NA)
    }
    
    # x axis on the bottom band only
    if (ag == "high"){
      axis(1)
      mtext(expression(pi[S]), side = 1, line = 2.2, cex = 0.95)
    }
    
    axis(2, at = pretty(y_rng), las = 2)
    if (ag == "ns")
      mtext(expression("Residual " * italic(H)),
            side = 2, line = 2.6, cex = 0.95)
    
    # band title inside the box, top left
    u <- par("usr")
    text(u[1] + diff(u[1:2]) * 0.015, u[4] - diff(u[3:4]) * 0.03,
         band_lab[ag], adj = c(0, 1), cex = 0.8, col = "grey20")
    
    # rank correlation, top centre
    rho <- suppressWarnings(cor.test(d[call == ag]$pi_s, d[call == ag]$rH,
                                     method = "spearman"))
    
    p_lab <- if (rho$p.value < 0.001) "< 0.001" else sprintf("= %.3f", rho$p.value)
    
    legend("top", bty = "n", cex = 0.8,
           legend = as.expression(bquote(rho ~ "=" ~ .(sprintf("%.2f", rho$estimate)) *
                                           "," ~ italic(P) ~ .(p_lab))))
    
    if (ag == "low") {
      panel_tag("c", dx = 0.13, line = 0.2)
      
      # frequency key in the top right of the low band, as in Fig. 4a
      k_key <- c(10, 50, 150, 250)
      k_key <- k_key[k_key <= max(d$k)]
      
      legend("topright", bty = "n", cex = 0.8, pch = 16, col = "grey70",
             pt.cex = cex_k(k_key), y.intersp = 1,
             title = "Pangenome frequency", title.adj = 0, title.cex = 0.72,
             legend = k_key)
    }
  }
  
}



#PNG

png(paste0(outdir_fig, "/allelic_diversity_length_resid.png"),
    width = 180, height = 170, units = "mm", res = 600,
    pointsize = 7, type = "cairo")

draw_allelic_diversity_resid(); dev.off()


postscript(paste0(outdir_fig, "/ms_eps/allelic_diversity_length_resid.eps"),
         width = 180 / 25.4, height = 170 / 25.4, paper = "special",
         pointsize = 7, family = "Helvetica", onefile = FALSE)

draw_allelic_diversity_resid(); dev.off()
