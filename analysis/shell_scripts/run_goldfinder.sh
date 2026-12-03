#!/bin/bash

time python $HOME/goldfinder/goldfinder/goldfinder.py \
	-i gene_presence_absence.csv \
	-f roary \
	-t pang_gub_tree.newick \
	--preprocess \
	-c both \
	--seed 42

