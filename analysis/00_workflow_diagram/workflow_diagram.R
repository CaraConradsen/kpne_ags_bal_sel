# ########################################################## ####
# Workflow diagram for the README                            ####
# Author:    Cara Conradsen                                  ####
# ########################################################## ####

# Script purpose ####
# Reads the targets pipeline (_targets.R) without running it and writes a
# Mermaid flowchart into README.md, between the workflow markers.
# GitHub renders Mermaid directly.

readme   <- "./README.md"
mmd_file <- "./analysis/00_workflow_diagram/workflow.mmd"

# group titles, keyed on the target name prefix
grp_lab <- c(ext = "External inputs",
             s02 = "2. Remove clones",
             s04 = "4. Assemble datasets",
             s05 = "5. Pangraph synteny",
             s06 = "6. piS and segregating sites",
             s07 = "7. HGT, synteny and AG sets",
             s09 = "9. Empirical vs neutral",
             s10 = "10. Outlier function",
             fig  = "Main figures",
             figS = "Supplementary figures")

ext_lab <- c(ext_spark_meta       = "SpARK metadata",
             ext_mash             = "Mash distances",
             ext_pirate           = "PIRATE",
             ext_eggnog           = "eggNOG-mapper, COG 2024",
             ext_mge              = "MGE annotations",
             ext_trees            = "Gubbins trees",
             ext_goldfinder       = "Goldfinder",
             ext_pangraph         = "Pangraph (WSL)",
             ext_msprime          = "msprime (WSL)",
             ext_hpc              = "Neutral expectation (HPC)",
             ext_focal_outlier_ags = "focal_outlier_ags.csv")

# Build the flowchart -----------------------------------------------------

build_mermaid <- function(nodes, edges, labels) {

  grp <- sub("_.*", "", nodes)
  grp[grepl("^fig[0-9]", grp)] <- "fig"
  grp[grepl("^figS", grp)]     <- "figS"

  out <- c("flowchart LR",
           "  classDef ext fill:#f2f2f2,stroke:#888,stroke-dasharray: 4 3",
           "  classDef fig fill:#e8f1fb,stroke:#3FA9F5")

  for (g in intersect(names(grp_lab), grp)) {
    out <- c(out, sprintf('  subgraph g_%s ["%s"]', g, grp_lab[[g]]))
    for (n in nodes[grp == g]) {
      out <- c(out, sprintf('    %s["%s"]', n, labels[[n]]))
    }
    out <- c(out, "  end")
  }

  out <- c(out, sprintf("  %s --> %s", edges$from, edges$to))

  out <- c(out,
           sprintf("  class %s ext", paste(nodes[grp == "ext"], collapse = ",")),
           sprintf("  class %s fig", paste(nodes[grp %in% c("fig", "figS")], collapse = ",")))
  out
}

# Read the pipeline -------------------------------------------------------

net <- tar_network(targets_only = TRUE)

nodes <- net$vertices$name[!endsWith(net$vertices$name, "_script")]
edges <- net$edges[net$edges$from %in% nodes & net$edges$to %in% nodes, ]

# label each step with the script it runs
man    <- tar_manifest(fields = c("name", "command"))
scr    <- man[endsWith(man$name, "_script"), ]
labels <- setNames(basename(sub('^c\\("([^"]+)".*$', "\\1", scr$command)),
                   sub("_script$", "", scr$name))
labels <- c(labels, ext_lab)

# figure number above the script name
is_fig <- grepl("^fig", names(labels))
labels[is_fig] <- paste0("Fig. ", sub("^fig([0-9S]+)_.*", "\\1", names(labels)[is_fig]),
                         "<br/>", labels[is_fig])

mmd <- build_mermaid(nodes, edges, labels)

writeLines(mmd, mmd_file)

# Insert into README.md ---------------------------------------------------

rd    <- readLines(readme)
start <- grep("<!-- workflow start -->", rd, fixed = TRUE)
end   <- grep("<!-- workflow end -->", rd, fixed = TRUE)

if (length(start) == 1 && length(end) == 1) {
  rd <- c(rd[1:start], "```mermaid", mmd, "```", rd[end:length(rd)])
  writeLines(rd, readme)
} else {
  message("README.md has no workflow markers; diagram written to ", mmd_file)
}


# Interactive network for GitHub Pages ------------------------------------
# docs/index.html is served at https://caraconradsen.github.io/kpne_ags_bal_sel/
# needs visNetwork and pandoc (bundled with RStudio)

html_dir <- "./docs"
if (file.exists(html_dir)==FALSE) dir.create(html_dir)

net_html <- tar_visnetwork(targets_only = TRUE, outdated = FALSE,
                           exclude = ends_with("_script"))

unlink(file.path(html_dir, "index_files"), recursive = TRUE) # left by earlier runs

htmlwidgets::saveWidget(net_html, file.path(normalizePath(html_dir), "index.html"),
                        selfcontained = TRUE, title = "kpne_ags_bal_sel workflow")

unlink(file.path(html_dir, "index_files"), recursive = TRUE)
