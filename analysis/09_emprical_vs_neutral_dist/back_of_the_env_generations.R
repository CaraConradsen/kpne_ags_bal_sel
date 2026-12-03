
alpha_fdr = 0.05

gene_pvals <- fread(paste0(outdir_dat, "/gene_pvals_fdr.csv"))
gene_pvals[, call := "ns"]
gene_pvals[p_bh < alpha_fdr & seg_sites > expected_S, call := "high"]
gene_pvals[p_bh < alpha_fdr & seg_sites < expected_S, call := "low"]
gene_pvals[, call := factor(call, levels = c("ns", "high", "low"))]


# high
high_out_ags <- gene_pvals[call=="high"]

sum_high <- high_out_ags[, .(mean = mean(pi_s), median = median(pi_s),
        min = min(pi_s), max = max(pi_s))]

sum_high/ (6.34e-7)# age_years
sum_high/(4.07E-10) #age_gens

# ns
non_out_ags <- gene_pvals[call=="ns"]

sum_non <- non_out_ags[, .(mean = mean(pi_s), median = median(pi_s),
                             min = min(pi_s), max = max(pi_s))]

sum_non/ (6.34e-7)# age_years
sum_non/(4.07E-10) #age_gens

