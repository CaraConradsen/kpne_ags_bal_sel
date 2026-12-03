# params --------------------------------------------------------------

q_cut  <- 0.05
min_n  <- 2      # STs carrying fewer copies than this are pooled as "other"
seedy  <- 21     # allele palette seed

allele_dt <- fread(paste0(outdir_dat, "/allele_counts_by_ST.csv"))

# gene_div(), collapse_st() and plot_allele_st()
source("./analysis/10_outlier_function/ags_alleles_by_ST_plot.R")

# Focal AGs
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
            "glpT", "rplR", "ttdA", "tdh"),
  label = c("wzm, O-antigen export permease",
            "wzt, O-antigen export ATP-binding protein",
            "glf, UDP-galactopyranose mutase (O-antigen)",
            "wbbM, O-antigen glycosyltransferase",
            "vgrG, T6SS tip protein",
            "tssA, T6SS assembly protein",
            "abiEi, Phage defence antitoxin",
            "abiEii, Phage defence toxin",
            "asr, Acid resistance protein",
            "chrA, Chromate transporter",
            "acoA, Acetoin dehydrogenase E1 alpha",
            "acoB, Acetoin dehydrogenase E1 beta",
            "phyH, Ectoine dioxygenase",
            "phyH, Phytanoyl-CoA dioxygenase",
            "sorF, Sorbose PTS EIIA",
            "sorC, Sorbitol operon regulator",
            "glpT, Glycerol-3-phosphate transporter (fosfomycin uptake)",
            "rplR, 50S ribosomal protein L18",
            "ttdA, Fumarate hydratase",
            "tdh, NAD(P)-dependent alcohol dehydrogenase"))

# genes shown as allele-frequency panels, in plotting order
panel_genes <- c("g004051", "g000322", "g001058", "g003299", "g003974")

# Outlier calls -----------------------------------------------------------

gene_pvals <- fread(paste0(outdir_dat, "/gene_pvals_fdr.csv"),
                    select = c("gene_family", "freq", "seg_sites", "syn_sites",
                               "expected_S", "p_bh", "pi_s"))

gene_pvals[, s_per_site := seg_sites / syn_sites]
gene_pvals[, call := fcase(p_bh < q_cut & seg_sites > expected_S, "high",
                           p_bh < q_cut & seg_sites < expected_S, "low",
                           default = "ns")]

# Allelic diversity -------------------------------------------------------

st_cols <- grep("^ST", names(allele_dt), value = TRUE)

allele_counts <- allele_dt[, .(gene_family, allele_name,
                               n_all = rowSums(.SD)), .SDcols = st_cols]

allele_stats <- allele_counts[n_all > 0,
                              .(k         = sum(n_all),
                                n_alleles = .N,
                                H         = gene_div(n_all)),
                              by = gene_family]

allele_stats <- gene_pvals[allele_stats, on = .(gene_family)]
allele_stats[focal_dt, on = .(gene_family), `:=`(short = i.short, label = i.label)]

# highlighted genes, as in dist_seg_sites_vs_neutral.R
tc <- fread(paste0(outdir_dat, "/focal_outlier_ags.csv"),
            select = c("gene_family", "consensus_gene_name"))
allele_stats[, hl_short := NA_character_]
allele_stats[tc, on = .(gene_family), hl_short := i.consensus_gene_name]

stopifnot(allele_stats[, all(k == freq)],
          nrow(allele_stats) == uniqueN(gene_pvals$gene_family))

setorder(allele_stats, -H)
allele_stats[!is.na(short)]

allele_stats[, is_cloud := fcase(freq * 100 <= 15 * 260, "y", 
                                 default = "n")]

allele_stats[is.finite(pi_s)]

fwrite(allele_stats, paste0(outdir_dat, "/ag_allele_stats.csv"))

# Compare rho(H, pi_S) between call classes --------------------------------
# Fisher's r-to-z on Spearman's rho, Var(z) = 1.06 / (n - 3) (Fieller et al. 1957)

rho_dt <- allele_stats[is.finite(pi_s) & is.finite(H),
                       .(rho = cor(pi_s, H, method = "spearman"), n = .N),
                       by = call]

rho_z <- function(c1, c2, v = 1) {
  a  <- rho_dt[call == c1]; b <- rho_dt[call == c2]
  z  <- (atanh(a$rho) - atanh(b$rho)) / sqrt(v / (a$n - 3) + v / (b$n - 3))
  data.table(comparison = paste0(c1, " vs ", c2),
             rho_1 = a$rho, n_1 = a$n, rho_2 = b$rho, n_2 = b$n,
             var_k = v, z = z, p = 2 * pnorm(-abs(z)))
}

rho_cmp <- rbind(rho_z("ns", "high", v = 1),      # Fisher
                 rho_z("ns", "high", v = 1.06))   # Fieller
rho_cmp


# Panel helper ------------------------------------------------------------

# panel letter in the top margin
panel_tag <- function(tag, dx = 0.11, line = 0.3) {
  u <- par("usr")
  mtext(tag, side = 3, line = line, at = u[1] - diff(u[1:2]) * dx,
        adj = 0, font = 2, cex = 1.15, xpd = NA)
}

# Figure ------------------------------------------------------------------

draw_allelic_diversity <- function(){
  
  # three bands of a on the left, b-f on the right
  par(cex = 1)
  
  x_split <- 0.44                   # share of the width given to a
  din     <- par("din")[2]          # device height, inches
  csi     <- par("csi")             # height of one margin line, inches
  
  # bottom and top margins (lines) of each band of a, top to bottom
  mar_a <- list(low  = c(0.4, 1.4),
                ns   = c(0.4, 0.4),
                high = c(3.4, 0.4))
  
  plot_h  <- (din - sum(unlist(mar_a)) * csi) / 3
  fig_h   <- vapply(mar_a, function(m) plot_h + sum(m) * csi, numeric(1)) / din
  fig_top <- pmin(1, 1 - cumsum(c(0, fig_h[-3])))
  fig_bot <- pmax(0, fig_top - fig_h)
  
  # ST label size across b-f
  cex_st <- 0.72
  
  ## (a) all genes by call, highlighted genes labelled ---------------------
  # point area tracks pangenome frequency on a sqrt scale
  
  call_col <- c(high = "#3FA9F5", low = "#F26C2A", ns = "grey40")
  band_lab <- c(low = "Low outliers", ns = "Non-outlier", high = "High outlier")
  
  cex_k <- function(k, lo = 0.5, hi = 1.1) {
    lo + (hi - lo) * (sqrt(k) - sqrt(min(allele_stats$k))) /
      (sqrt(max(allele_stats$k)) - sqrt(min(allele_stats$k)))
  }
  
  # one x scale for all three bands
  x_lim <- c(0, max(allele_stats[is.finite(pi_s), pi_s]) * 1.05)
  
  # hand placed labels; lx, ly label anchor (NA keeps the point)
  lab_fix <- data.table(
    gene_family = c("g000322", "g001058", "g001147",   # wbbM, chrA, glf
                    "g005162", "g005811",              # cas1, cas5
                    "g006512", "g005291"),             # cas1, casB
    lx  = c(0.0255, 0.0420, 0.0420, 0.0125, 0.0125, NA, NA),
    ly  = c(0.970,  0.930,  0.780,  0.735,  0.655,  NA, NA),
    pos = c(2, 4, 4, 4, 4, 3, 4))
  
  for (j in seq_along(mar_a)) {
    
    ag <- names(mar_a)[j]
    
    par(fig = c(0, x_split, fig_bot[j], fig_top[j]), new = j > 1,
        mar = c(mar_a[[ag]][1], 4, mar_a[[ag]][2], 0.6), bty = "o")
    
    hl <- allele_stats[call == ag & !is.na(hl_short)]
    
    plot(NA, xlim = x_lim, ylim = c(0, 1.1),
         xaxt = "n", yaxt = "n", xlab = "", ylab = "")
    
    # largest first, so that common genes do not hide behind rare ones
    setorder(allele_stats, -k)
    
    with(allele_stats[call == ag],
         points(pi_s, H, pch = 16, cex = cex_k(k),
                col = adjustcolor(call_col[call], 0.30)))
    
    if (nrow(hl) > 0){
      # alternate labels of crowded points
      setorder(hl, pi_s)
      xs <- hl$pi_s / diff(x_lim)
      ys <- hl$H / diff(range(allele_stats[call == ag]$H))
      dm <- as.matrix(dist(cbind(xs, ys))); diag(dm) <- Inf
      crowded <- apply(dm, 1, min) < 0.12
      lab_pos <- rep(4, nrow(hl))
      lab_pos[crowded] <- rep(c(4, 2, 3, 1), length.out = sum(crowded))
      lab_pos[lab_pos == 1 & hl$H < 0.10] <- 3    # keep labels off the axis
      lab_pos[lab_pos == 3 & hl$H > 0.96] <- 1    # and off the top
      
      hl[, `:=`(lx = pi_s, ly = H, pos = lab_pos,
                off = 0.35 + 0.55 * cex_k(k))]
      
      # hand placed labels override the rule; moved labels get a leader line
      hl[lab_fix, on = .(gene_family),
         `:=`(lx = fcoalesce(i.lx, lx), ly = fcoalesce(i.ly, ly), pos = i.pos)]
      hl[, moved := lx != pi_s | ly != H]
      hl[moved == TRUE, off := 0.15]
      
      # leaders first, so that the points sit on top of them
      with(hl[moved == TRUE],
           segments(pi_s, H, lx, ly, col = "grey40", lwd = 0.5))
      
      with(hl,
           points(pi_s, H, pch = 21, cex = cex_k(k) + 0.35,
                  bg = adjustcolor(call_col[call], 0.95), 
                  col = "grey15", lwd = 0.7))
      
      text(hl$lx, hl$ly, hl$hl_short, pos = hl$pos, offset = hl$off,
           cex = 0.72, font = 3, xpd = NA)
    }
    
    # ticks on every band, tick labels and title on the bottom band only
    if (ag == "high"){
      axis(1, labels = ag == "high")
      mtext(expression(pi[S]), side = 1, line = 2.2, cex = 0.95)
    }
    
    axis(2, at = seq(0, 1, 0.2), las = 2)
    if (ag == "ns")
      mtext(expression("Protein allelic diversity (" * italic(H) * ")"),
            side = 2, line = 2.6, cex = 0.95)
    
    # band title inside the box, top left
    u <- par("usr")
    text(u[1] + diff(u[1:2]) * 0.015, u[4] - diff(u[3:4]) * 0.03,
         band_lab[ag], adj = c(0, 1), cex = 0.8, col = "grey20")
    
    # rank correlation, top centre
    rho <- suppressWarnings(cor.test(allele_stats[call == ag]$pi_s,
                                     allele_stats[call == ag]$H,
                                     method = "spearman"))
    
    p_lab <- if (rho$p.value < 0.001) "< 0.001" else sprintf("= %.3f", rho$p.value)
    
    legend("top", bty = "n", cex = 0.8,
           legend = as.expression(bquote(rho ~ "=" ~ .(sprintf("%.2f", rho$estimate)) *
                                           "," ~ italic(P) ~ .(p_lab))))
    
    if (ag == "low") {
      panel_tag("a", dx = 0.13, line = 0.2)
      
      # frequency key
      k_key <- c(10, 50, 150, 250)
      k_key <- k_key[k_key <= max(allele_stats$k)]
      
      legend("topright", #inset = c(0.01, 0.10),
             bty = "n", cex = 0.8, pch = 16, col = "grey70",
             pt.cex = cex_k(k_key), y.intersp = 1,
             title = "Pangenome frequency", title.adj = 0, title.cex = 0.72,
             legend = k_key)
    }
  }
  
  ## (b-f) allele frequencies by ST ----------------------------------------
  
  fig_r <- seq(1, 0, length.out = length(panel_genes) + 1)
  
  # one bar scale across b-f
  st_sc <- st_scale_for(panel_genes, min_n = min_n)
  
  for (i in seq_along(panel_genes)) {
    
    par(fig = c(x_split, 1, fig_r[i + 1], fig_r[i]), new = TRUE,
        mar = c(4.4, 3.8, 3.2, 0.8))
    
    plot_allele_st(panel_genes[i],
                   gname = focal_dt[gene_family == panel_genes[i], label],
                   min_n = min_n, seedy = seedy, srt_st = 90,
                   cex_st = cex_st, st_scale = st_sc)
    
    panel_tag(letters[i + 1], dx = 0.10, line = 1.9)
  }
  
}



#PNG

png(paste0(outdir_fig, "/ms_png/allelic_diversity.png"),
    width = 183, height = 170, units = "mm", res = 600,
    pointsize = 7, type = "cairo")

draw_allelic_diversity(); dev.off()

#PDF

cairo_pdf(paste0(outdir_fig, "/ms_pdf/allelic_diversity.pdf"),
          width = 183 / 25.4, height = 170 / 25.4,
          pointsize = 7, family = "Arial")

draw_allelic_diversity(); dev.off()

#EPS

cairo_ps(paste0(outdir_fig, "/ms_eps/allelic_diversity.eps"),
         width = 183 / 25.4, height = 170 / 25.4,
         pointsize = 7, family = "Arial")

draw_allelic_diversity(); dev.off()
