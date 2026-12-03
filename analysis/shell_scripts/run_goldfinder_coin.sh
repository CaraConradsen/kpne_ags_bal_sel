#!/bin/bash

time python $HOME/goldfinder/goldfinder/goldfinder.py \
	-i gene_presence_absence.csv \
	-f roary \
	-t pang_gub_tree.newick \
	--preprocess \
	-s coinfinder \
	-c both \
	--seed 42 \
	-o ./coin_output

