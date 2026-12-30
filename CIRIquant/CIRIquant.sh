#!/usr/bin/env bash
set -euo pipefail

sample=$1
indir=$2
oudir=$3
ncpu=$4
config=$5
prefix=${sample}

source "${config}"

ENV_PATH=${ENV_CIRIQUANT}
MICROMAMBA=${MICROMAMBA}

outdir2="${oudir}/${prefix}.CIRI"
mkdir -p "${outdir2}"
cd "${outdir2}"

echo "Start CIRIquant for ${sample} at $(date)"

if [ -s "../${prefix}.CIRI.bed" ]; then
    echo "Final result exists and is not empty, skipped this sample."
    exit 0
fi

rm -rf align circ "${prefix}.gtf" "${prefix}.log"

export OMP_NUM_THREADS="${ncpu}"
export OPENBLAS_NUM_THREADS="${ncpu}"
export MKL_NUM_THREADS="${ncpu}"

"${MICROMAMBA}" run -p "${ENV_PATH}" \
    CIRIquant -t "${ncpu}" \
        -1 "${indir}/${sample}_1.fastq.gz" \
        -2 "${indir}/${sample}_2.fastq.gz" \
        --config "${CIRI_config}" \
        --no-gene \
        -o "${outdir2}" \
        -p "${sample}" \
        -v

if [ ! -s "${prefix}.gtf" ]; then
    echo "[ERROR] CIRIquant failed: ${prefix}.gtf not generated" >&2
    exit 1
fi

awk -F'\t' -v OFS='\t' '
/^#/ { next }
{
    gene_id = ""; gene_name = ""; bsj = 0
    n = split($9, parts, ";")
    for (i = 1; i <= n; i++) {
        p = parts[i]
        sub(/^[ \t]+/, "", p)
        sub(/[ \t]+$/, "", p)
        key = p
        sub(/[ \t].*$/, "", key)
        val = p
        sub(/^[^ \t]+[ \t]*/, "", val)
        gsub(/"/, "", val)
        if (key == "gene_id") gene_id = val
        else if (key == "gene_name") gene_name = val
        else if (key == "bsj") bsj = val
    }
    print $1, $4 - 1, $5, $7, gene_id, gene_name, int(bsj)
}' "${prefix}.gtf" > "../${prefix}.CIRI.bed"

if [ ! -s "../${prefix}.CIRI.bed" ]; then
    echo "[ERROR] CIRIquant produced an empty BED: ${prefix}.CIRI.bed" >&2
    exit 1
fi

rm -f "${prefix}.gtf" "${prefix}.log"
rm -rf align circ

echo "Done for ${sample}, final result should be ${prefix}.CIRI.bed"
echo "End CIRIquant for ${sample} at $(date)"
