#!/usr/bin/env bash
set -euo pipefail

sample=$1
indir=$2
oudir=$3
ncpu=$4
config=$5
prefix=${sample}

source "${config}"

ENV_PATH=${ENV_CIRCRNA_FINDER}
MICROMAMBA=${MICROMAMBA}

outdir2="${oudir}/${prefix}.circRNA_finder"
mkdir -p "${outdir2}"
cd "${outdir2}"

echo "Start circRNA_finder for ${sample} at $(date)"

if [ -s "../${prefix}.circRNA_finder.bed" ]; then
    echo "Final result exists and is not empty, skipped this sample."
    exit 0
fi

rm -rf ./*

echo "1. Aligning reads with STAR..."

"${MICROMAMBA}" run -p "${ENV_PATH}" \
  STAR \
  --readFilesIn "${indir}/${sample}_1.fastq.gz" "${indir}/${sample}_2.fastq.gz" \
  --readFilesCommand zcat \
  --runThreadN "${ncpu}" \
  --genomeDir "${gdir}" \
  --chimSegmentMin 20 \
  --chimScoreMin 1 \
  --alignIntronMax 100000 \
  --chimOutType Junctions SeparateSAMold \
  --outFilterMismatchNmax 4 \
  --alignTranscriptsPerReadNmax 100000 \
  --outFilterMultimapNmax 2 \
  --outFileNamePrefix "${sample}." \
  > "${sample}.STAR.stdout.log" 2> "${sample}.STAR.stderr.log"

echo "2. Running circRNA_finder post-processing..."

"${MICROMAMBA}" run -p "${ENV_PATH}" \
  postProcessStarAlignment.pl \
  --starDir ./ \
  --outDir ./ \
  > "${sample}.postprocess.log" 2>&1

[ -s "${prefix}.filteredJunctions.bed" ] || { echo "[ERROR] filteredJunctions.bed not generated" >&2; exit 1; }

echo "3. Generating BED output..."

awk -v OFS="\t" '{print $1,$2,$3,$6,$5}' \
  "${prefix}.filteredJunctions.bed" \
  > "../${prefix}.circRNA_finder.bed"

if [ ! -s "../${prefix}.circRNA_finder.bed" ]; then
    echo "[ERROR] circRNA_finder produced an empty BED: ${prefix}.circRNA_finder.bed" >&2
    exit 1
fi

rm -rf \
  *.sam \
  *.bam \
  *.bai \
  *.junction \
  *.tab \
  Log.* \
  *.log \
  *_STARtmp \
  *_STARgenome

echo "Done for ${sample}, final result: ../${prefix}.circRNA_finder.bed"
echo "End circRNA_finder for ${sample} at $(date)"
