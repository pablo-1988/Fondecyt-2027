#!/usr/bin/env bash
# Preprocess Growth Profiler / plate reader output files into a unified CSV.
# Usage: bash plate_reader_preprocessing.sh <raw_dir> <output_dir>

set -euo pipefail

RAW_DIR="${1:?Usage: $0 <raw_dir> <output_dir>}"
OUT_DIR="${2:?Usage: $0 <raw_dir> <output_dir>}"

mkdir -p "$OUT_DIR"

OUTPUT_FILE="$OUT_DIR/growth_curves.csv"
HEADER_WRITTEN=false

echo "Processing plate reader files in $RAW_DIR..."

for f in "$RAW_DIR"/*.csv; do
    [ -f "$f" ] || continue

    if [ "$HEADER_WRITTEN" = false ]; then
        head -1 "$f" > "$OUTPUT_FILE"
        HEADER_WRITTEN=true
    fi

    tail -n +2 "$f" >> "$OUTPUT_FILE"
    echo "  Added: $(basename "$f")"
done

N=$(tail -n +2 "$OUTPUT_FILE" | wc -l | tr -d ' ')
echo "Done. $N data rows written to $OUTPUT_FILE"
