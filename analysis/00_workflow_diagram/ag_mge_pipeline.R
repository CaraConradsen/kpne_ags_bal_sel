# ########################################################## ####
# AG introductions in KLEBSIELLA                             ####
# Author:    Cara Conradsen                                  ####
# ########################################################## ####

# Methods diagram for the README, following the manuscript Methods.
# Written to ./analysis/00_workflow_diagram/methods_pipeline.svg

library(DiagrammeRsvg)

# AG pipeline ----------------------------------------------------------
diagram <- DiagrammeR::grViz("digraph{
graph [layout = dot, fontname = Arial, rankdir = TB, pad=0]

node[shape = rectangle, style=\"rounded,filled\", fillcolor = white, margin = 0.25, fontname = Arial]
kpne_assemblies[label = <SpARK <i>K. pneumoniae</i> hybrid assemblies, <i>n</i> = 412<br/><font face='Courier New'>Unicycler v0.4.8</font><br/>Illumina: PRJEB27342, Oxford Nanopore: PRJEB66363>]
kpne_data[label = <Detect and remove clones, <i>n</i> = 260<br/><font face='Courier New'>Mash, R: stats</font>>]
kaptive[label = <Assign O loci and O types<br/><font face='Courier New'>Kaptive v3.3.2</font>>]
bakta_anno[label = <Annotate genomes<br/><font face='Courier New'>Bakta v1.11.2</font>>]

subgraph cluster_0 {
graph[shape = rectangle]
bgcolor = grey90
color = grey90

label = \"Mobile genetic elements\";
labeljust = l;
node[shape = rectangle, style=\"rounded,filled\", fillcolor = white, margin = 0.25]
prophage[label = <Prophages<br/><font face='Courier New'>PHASTEST</font>>]
ices[label = <ICEs and IMEs<br/><font face='Courier New'>ICEfinder v2.0</font>>]
integrons[label = <Integrons<br/><font face='Courier New'>IntegronFinder v2.0.5</font>>]
IS[label = <IS elements<br/><font face='Courier New'>ISEScan, Bakta ISfinder</font>>]
}

subgraph cluster_4 {
graph[shape = rectangle]
bgcolor = lightcoral
color = lightcoral

label = \"Pangenome\";
labeljust = l;
node[shape = rectangle, style=\"rounded,filled\", fillcolor = white, margin = 0.25]
PIRATE[label = <Gene families, paralogs, fission/fusion<br/><font face='Courier New'>PIRATE v1.0.5</font>>]
ag_align[label = <Gene alignments<br/><font face='Courier New'>MAFFT v7.310</font>>]
syn_sites[label = <Synonymous sites (4- and 2-fold), &pi;<sub>S</sub>, &theta;<sub>W</sub>, <i>S</i><br/><font face='Courier New'>R: data.table</font>>]
}

subgraph cluster_1 {
graph[shape = rectangle]
bgcolor = darkseagreen1
color = darkseagreen1

label = \"Synteny\";
labeljust = l;
node[shape = rectangle, style=\"rounded,filled\", fillcolor = white, margin = 0.25]
pangraph[label = <Genome pangraph<br/><font face='Courier New'>PanGraph v1.2.1, minimap2</font>>]
msu[label = <Core-blocks, <i>n</i> = 30<br/><font face='Courier New'>pypangraph v0.1.3</font>>]
junctions[label = <Map AGs to flanking core genes<br/><font face='Courier New'>R: data.table, GenomicRanges</font>>]
}

subgraph cluster_2 {
graph[shape = rectangle]
bgcolor = cornsilk1
color = cornsilk1

label = \"Recombination-free core phylogeny\";
labeljust = l;
node[shape = rectangle, style=\"rounded,filled\", fillcolor = white, margin = 0.25]
core_align[label = <Core genome alignment<br/><font face='Courier New'>PanGraph v1.2.1</font>>]
core_gub[label = <Remove recombination<br/><font face='Courier New'>Gubbins v3.3.5</font>>]
core_tree[label = <Core phylogeny, 100 bootstraps<br/><font face='Courier New'>FastTree, RAxML v8.2.12</font>>]
}

subgraph cluster_5 {
graph[shape = rectangle]
bgcolor = thistle1
color = thistle1

label = \"Remove multiple introductions\";
labeljust = l;
node[shape = rectangle, style=\"rounded,filled\", fillcolor = white, margin = 0.25]
pis_filter[label = <High &pi;<sub>S</sub> filter (median + 3 IQR)<br/><font face='Courier New'>R: stats</font>>]
syn_filter[label = <Non-syntenic filter, 4,071 AGs<br/><font face='Courier New'>R: data.table</font>>]
}

subgraph cluster_3 {
graph[shape = rectangle]
bgcolor = lightblue
color = lightblue

label = \"Neutral coalescent null\";
labeljust = l;
node[shape = rectangle, style=\"rounded,filled\", fillcolor = white, margin = 0.25]
alpha[label = <Calibrate growth rate &alpha; on core &pi;<sub>S</sub>/&theta;<sub>W</sub><br/><font face='Courier New'>msprime v1.4.2</font>>]
theta[label = <Calibrate &theta; on core &pi;<sub>S</sub><br/><font face='Courier New'>msprime v1.4.2</font>>]
subtree[label = <Simulate 500,000 genealogies,<br/>sum subtree branch lengths<br/><font face='Courier New'>msprime v1.4.2</font>>]
poissons[label = <Poisson expectation of <i>S</i> per AG<br/><font face='Courier New'>R: stats</font>>]
null_vs_emp[label = <Two-sided <i>P</i>, BH FDR, outliers<br/><font face='Courier New'>R: stats</font>>]
}

subgraph cluster_6 {
graph[shape = rectangle]
bgcolor = peachpuff1
color = peachpuff1

label = \"Characterisation of outliers\";
labeljust = l;
node[shape = rectangle, style=\"rounded,filled\", fillcolor = white, margin = 0.25]
cog[label = <COG categories<br/><font face='Courier New'>eggNOG-mapper v2.1.13, eggNOG v7,<br/>COG 2024</font>>]
fisher[label = <COG enrichment<br/><font face='Courier New'>R: Fisher's exact test</font>>]
protein_H[label = <Protein allelic diversity, <i>H</i><br/><font face='Courier New'>R: Biostrings</font>>]
goldfinder[label = <Co-occurrence<br/><font face='Courier New'>Goldfinder</font>>]
treewas[label = <Ecological association<br/><font face='Courier New'>R: treeWAS</font>>]
}

kpne_assemblies -> kpne_data -> bakta_anno -> PIRATE -> ag_align -> syn_sites
kpne_data -> kaptive
kpne_data -> {prophage ices integrons IS}
bakta_anno -> IS
kpne_data -> pangraph -> msu -> junctions
PIRATE -> junctions
pangraph -> core_align -> core_gub -> core_tree
syn_sites -> pis_filter -> syn_filter
junctions -> syn_filter
syn_sites -> alpha -> theta -> subtree -> poissons
syn_filter -> poissons -> null_vs_emp
null_vs_emp -> {cog protein_H goldfinder treewas}
cog -> fisher
core_tree -> {goldfinder treewas}
}")

diagram

# Export as SVG for the README
writeLines(export_svg(diagram),
           "./analysis/00_workflow_diagram/methods_pipeline.svg")
