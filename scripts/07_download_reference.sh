#!/usr/bin/env bash
set -euo pipefail

# Download Williams 82 soybean reference annotation
# Annotation version: Wm82.a2.v1
# Source: SoyBase

mkdir -p data/reference

URL="https://data.soybase.org/Glycine/max/annotations/Wm82.gnm2.ann1.RVB6/glyma.Wm82.gnm2.ann1.RVB6.gene_models_main.gff3.gz"

OUT="data/reference/soybean_Wm82.a2.v1.gff3.gz"

if [ ! -f "$OUT" ]; then
    curl -fL "$URL" -o "$OUT.tmp"
    gzip -t "$OUT.tmp"
    mv "$OUT.tmp" "$OUT"
fi

gzip -t "$OUT"

echo "Reference annotation verified successfully."
