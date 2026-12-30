#!/usr/bin/env bash
set -euo pipefail

REF_BASE=${REF_BASE}
THREADS=${THREADS:-4}
MICROMAMBA=${MICROMAMBA}

ENV_CE2=${ENV_CE2}
ENV_CIRIQUANT=${ENV_CIRIQUANT}
ENV_FINDCIRC=${ENV_FINDCIRC}
ENV_CIRCRNA_FINDER=${ENV_CIRCRNA_FINDER}

FASTA=${REF_FASTA:-${REF_BASE}/GRCh38.primary_assembly.genome.fa}
GTF=${REF_GTF:-${REF_BASE}/gencode.v34.annotation.gtf}
STAR_INDEX=${STAR_INDEX:-${REF_BASE}/STAR_index_2.7.10b}
BT2_PREFIX=${BT2_PREFIX:-${REF_BASE}/GRCh38.primary_assembly}
ANN_REF=${ANN_REF:-${REF_BASE}/hg38_ref.txt}
GENOME=${GENOME:-hg38}

LOG_FILE="${REF_BASE}/star_index_build.log"

for f in "$FASTA" "$GTF"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: Reference file not found: $f" >&2
    exit 1
  fi
done

if [ ! -s "${ANN_REF}" ]; then
  echo "===> Building Circexplorer2 refFlat annotation"
  mkdir -p "$(dirname "$ANN_REF")"
  ANN_REF_ABS=$(realpath -m "${ANN_REF}")
  tmpd=$(mktemp -d)
  if ! (cd "$tmpd" && "${MICROMAMBA}" run -p "${ENV_CE2}" \
      fetch_ucsc.py "${GENOME}" ref "${ANN_REF_ABS}"); then
    rm -rf "$tmpd"
    echo "ERROR: Circexplorer2 annotation generation failed" >&2
    exit 1
  fi
  rm -rf "$tmpd"
  if [ ! -s "${ANN_REF}" ]; then
    echo "ERROR: Circexplorer2 annotation generation failed" >&2
    exit 1
  fi
  echo "Circexplorer2 annotation created: ${ANN_REF}"
else
  echo "===> Circexplorer2 annotation exists, skipping..."
fi

echo "===> Genome index preparation"
echo "Log file: $LOG_FILE"

if [ ! -f "${BT2_PREFIX}.1.bt2" ]; then
  echo "===> bowtie2-build"
  "${MICROMAMBA}" run -p "${ENV_FINDCIRC}" \
    bowtie2-build \
    "${FASTA}" \
    "${BT2_PREFIX}"
else
  echo "===> Bowtie2 index exists at ${BT2_PREFIX}, skipping..."
fi

if [ ! -f "${FASTA}.bwt" ]; then
  echo "===> bwa index"
  "${MICROMAMBA}" run -p "${ENV_CIRIQUANT}" \
    bwa index -a bwtsw "${FASTA}"
else
  echo "===> bwa index exists at ${FASTA}.bwt, skipping..."
fi

if [ ! -f "${FASTA}.1.ht2" ]; then
  echo "===> hisat2-build"
  "${MICROMAMBA}" run -p "${ENV_CIRIQUANT}" \
    hisat2-build -p "${THREADS}" "${FASTA}" "${FASTA}"
else
  echo "===> hisat2 index exists at ${FASTA}.1.ht2, skipping..."
fi

if [ ! -d "${STAR_INDEX}" ] || [ ! -f "${STAR_INDEX}/Genome" ]; then
  echo "===> STAR genomeGenerate"
  echo "Start time: $(date)" | tee -a "$LOG_FILE"
  echo "FASTA: $FASTA" | tee -a "$LOG_FILE"
  echo "GTF: $GTF" | tee -a "$LOG_FILE"
  echo "Output: $STAR_INDEX" | tee -a "$LOG_FILE"
  echo "Threads: $THREADS" | tee -a "$LOG_FILE"
  echo "Environment: $ENV_CIRCRNA_FINDER" | tee -a "$LOG_FILE"

  if [ ! -d "$ENV_CIRCRNA_FINDER" ]; then
    echo "ERROR: Environment path does not exist: $ENV_CIRCRNA_FINDER" | tee -a "$LOG_FILE" >&2
    "${MICROMAMBA}" env list | tee -a "$LOG_FILE" || true
    exit 1
  fi

  rm -rf "${STAR_INDEX}"
  mkdir -p "${STAR_INDEX}"

  echo "Running STAR index construction..." | tee -a "$LOG_FILE"
  if ! "${MICROMAMBA}" run -p "$ENV_CIRCRNA_FINDER" \
      STAR \
        --runThreadN "${THREADS}" \
        --runMode genomeGenerate \
        --genomeDir "${STAR_INDEX}" \
        --genomeFastaFiles "${FASTA}" \
        --sjdbGTFfile "${GTF}" \
        --sjdbOverhang 100 \
        2>&1 | tee -a "$LOG_FILE"; then
    echo "ERROR: STAR index failed to build" | tee -a "$LOG_FILE" >&2
    exit 1
  fi

  echo "End time: $(date)" | tee -a "$LOG_FILE"

  if [ -f "${STAR_INDEX}/Genome" ]; then
    echo "STAR index built successfully" | tee -a "$LOG_FILE"
    echo "Index size: $(du -sh "${STAR_INDEX}")" | tee -a "$LOG_FILE"
  else
    echo "ERROR: STAR index failed to build" | tee -a "$LOG_FILE" >&2
    echo "Check log file: $LOG_FILE" | tee -a "$LOG_FILE" >&2
    exit 1
  fi
else
  echo "===> STAR index exists at ${STAR_INDEX}, skipping..."
  echo "Index size: $(du -sh "${STAR_INDEX}")"
fi

echo "Index preparation finished."
