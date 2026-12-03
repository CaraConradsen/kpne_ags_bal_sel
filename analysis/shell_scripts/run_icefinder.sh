#!/bin/bash

INPUT_DIR="./kpne_hybrid_260_gbk"
OUTPUT_BASE="./icefinder_results"
ICEFINDER="$HOME/icefinder-opt-main/icefinder-opt.py"

mkdir -p "$OUTPUT_BASE"
export ICEFINDER

find "$INPUT_DIR" -name "*.gbk" | parallel -j 12 '
    GBK_FILE={}
    BASENAME=$(basename "$GBK_FILE" .gbk)
    OUT_DIR="'$OUTPUT_BASE'/$BASENAME"
    mkdir -p "$OUT_DIR"
    python "$ICEFINDER" -i "$GBK_FILE" -o "$OUT_DIR"
'
