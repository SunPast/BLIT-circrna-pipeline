#!/bin/bash
set -euo pipefail

RAW_DIR=${RAW_FASTQ_DIR}
OUT_DIR=${FASTP_OUTDIR}
THREADS=${THREADS:-4}

mkdir -p "$OUT_DIR"

cd "$RAW_DIR"

echo "Starting fastp processing..."

while IFS= read -r r1; do
    r1="${r1#./}"

    if [[ "$r1" == *_1.fastq.gz ]]; then
        r2="${r1/_1.fastq.gz/_2.fastq.gz}"
        prefix=$(basename "$r1" _1.fastq.gz)
        output_r1="${prefix}_1.fastq.gz"
        output_r2="${prefix}_2.fastq.gz"
    elif [[ "$r1" == *_R1.fastq.gz ]]; then
        r2="${r1/_R1.fastq.gz/_R2.fastq.gz}"
        prefix=$(basename "$r1" _R1.fastq.gz)
        output_r1="${prefix}_R1.fastq.gz"
        output_r2="${prefix}_R2.fastq.gz"
    else
        echo "Skipping unexpected file: $r1"
        continue
    fi

    if [[ -s "$OUT_DIR/$output_r1" ]] && [[ -s "$OUT_DIR/$output_r2" ]]; then
        echo "Output already exists for $prefix, skipping..."
        continue
    fi

    if [[ ! -f "$r2" ]]; then
        echo "[ERROR] Paired file $r2 not found for $r1" >&2
        exit 1
    fi

    echo "Processing paired-end: $r1 and $r2"

    base_r1=$(basename "$r1")
    base_r2=$(basename "$r2")

    fastp -i "$r1" -I "$r2" \
          -o "$OUT_DIR/$base_r1" \
          -O "$OUT_DIR/$base_r2" \
          -w "$THREADS" \
          -j "$OUT_DIR/${prefix}.json" \
          -h "$OUT_DIR/${prefix}.html" \
          --detect_adapter_for_pe

    if [[ -s "$OUT_DIR/$base_r1" ]] && [[ -s "$OUT_DIR/$base_r2" ]]; then
        echo "Successfully processed: $prefix"
    else
        echo "[ERROR] Output files for $prefix were not created" >&2
        exit 1
    fi
done < <(find . -type f \( -name "*_1.fastq.gz" -o -name "*_R1.fastq.gz" \) | sort)

echo "Processing completed. Output directory: $OUT_DIR"
