INPUT_DIR="kpne_260_chr_fasta"
OUT_DIR="integron_finder_results"

mkdir -p "$OUT_DIR"

for fasta in "$INPUT_DIR"/*.fasta; do
    sample=$(basename "$fasta" .fasta)
    mkdir -p "$OUT_DIR/$sample"

    integron_finder \
        --cpu 10 \
		--func-annot \
		--pdf \
        --circ \
        --outdir "$OUT_DIR/$sample" \
        "$fasta"
done
