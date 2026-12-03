#!/usr/bin/env bash
set -euo pipefail

emapper.py \
  -i klebsiella_proteins.faa \
  --itype proteins \
  -m diamond \
  --sensmode sensitive \
  --dmnd_iterate yes \
  --score 60 \
  --pident 40 \
  --query_cover 60 \
  --subject_cover 60 \
  --tax_scope auto \
  --target_orthologs all \
  --cpu 16 \
  -o klebsiella_eggnog \
  --dbmem
