#!/usr/bin/env bash
# Batch colony phenotyping pipeline for evolution checkpoints.
# Processes plate reader files for all 40 evolution lines at each checkpoint.
# Usage: bash colony_phenotyping_pipeline.sh <raw_dir> <output_dir> <generation>

set -euo pipefail

RAW_DIR="${1:?Usage: $0 <raw_dir> <output_dir> <generation>}"
OUT_DIR="${2:?Usage: $0 <raw_dir> <output_dir> <generation>}"
GENERATION="${3:?Usage: $0 <raw_dir> <output_dir> <generation>}"

mkdir -p "$OUT_DIR/gen_${GENERATION}"

echo "Processing generation $GENERATION checkpoints from $RAW_DIR..."

COMBINED="$OUT_DIR/gen_${GENERATION}/evolved_phenotypes_gen${GENERATION}.csv"
HEADER_WRITTEN=false

for f in "$RAW_DIR"/gen_"${GENERATION}"_*.csv; do
    [ -f "$f" ] || continue

    LINE_ID=$(basename "$f" | sed 's/gen_[0-9]*_//;s/\.csv//')

    if [ "$HEADER_WRITTEN" = false ]; then
        # Add line_id column to header
        HEADER=$(head -1 "$f")
        echo "line_id,${HEADER}" > "$COMBINED"
        HEADER_WRITTEN=true
    fi

    # Prepend line_id to each data row
    tail -n +2 "$f" | awk -v lid="$LINE_ID" '{print lid","$0}' >> "$COMBINED"
    echo "  Processed: $LINE_ID"
done

N=$(tail -n +2 "$COMBINED" | wc -l | tr -d ' ')
echo "Done. Generation $GENERATION: $N colony measurements → $COMBINED"
