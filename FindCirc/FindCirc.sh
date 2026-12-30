#!/usr/bin/env bash
set -euo pipefail

sample=$1
indir=$2
oudir=$3
ncpu=$4
config=$5
prefix=${sample}

source "${config}"

ENV_PATH=${ENV_FINDCIRC}
MICROMAMBA=${MICROMAMBA}

outdir2="${oudir}/${prefix}.find_circ"
mkdir -p "${outdir2}"
cd "${outdir2}"

echo "Start find_circ for ${sample} at $(date)"

if [ -s "../${prefix}.find_circ.bed" ]; then
    echo "Final result exists and is not empty, skipped this sample."
    exit 0
fi

rm -f *.bam *.bai *.fastq *.fa *.log *.bed *.txt

export OMP_NUM_THREADS="${ncpu}"
export OPENBLAS_NUM_THREADS="${ncpu}"
export MKL_NUM_THREADS="${ncpu}"

echo "1. Aligning reads..."

"${MICROMAMBA}" run -p "${ENV_PATH}" bash -c '
set -euo pipefail

bowtie2 \
  -x "$1" \
  -q -1 "$2" -2 "$3" \
  --threads "$4" \
  --very-sensitive --score-min=C,-15,0 --reorder --mm \
  2> "$5" | \
samtools sort -@ "$4" -o "$6" -

samtools index -@ "$4" "$6"
' _ "${bt2_INDEX}" "${indir}/${sample}_1.fastq.gz" "${indir}/${sample}_2.fastq.gz" "${ncpu}" "${prefix}.bowtie2.log" "${prefix}.bam"

echo "2. Fetching unmapped reads"

"${MICROMAMBA}" run -p "${ENV_PATH}" bash -c '
set -euo pipefail

samtools view -@ "$1" -hbf 4 "$2" > "$3"
samtools index -@ "$1" "$3"
' _ "${ncpu}" "${prefix}.bam" "${prefix}.unmapped.bam"

echo "3. Splitting into anchors"

"${MICROMAMBA}" run -p "${ENV_PATH}" \
    unmapped2anchors.py "${prefix}.unmapped.bam" > "${prefix}.unmapped.fastq"

[ -s "${prefix}.unmapped.fastq" ] || { echo "[ERROR] unmapped.fastq empty" >&2; exit 1; }

echo "4. Aligning anchors and running find_circ"

"${MICROMAMBA}" run -p "${ENV_PATH}" bash -c '
set -euo pipefail

bowtie2 -q -U "$1" -x "$2" \
  --threads "$3" \
  --reorder --mm --very-sensitive --score-min=C,-15,0 \
  2> "$4" | \
find_circ.py -G "$5" -n "$6" \
  --stats "$7" \
  --reads "$8" \
  > "$9"
' _ "${prefix}.unmapped.fastq" "${bt2_INDEX}" "${ncpu}" "${prefix}.bowtie2.2nd.log" "${fasta}" "${prefix}" "${prefix}.sites.log" "${prefix}.spliced_reads.fa" "${prefix}.splice_sites.bed"

[ -s "${prefix}.splice_sites.bed" ] || { echo "[ERROR] splice_sites.bed not generated" >&2; exit 1; }

awk '$0 ~ /CIRCULAR/ && $0 !~ /chrM/ && $0 ~ /UNAMBIGUOUS_BP/ && $0 ~ /ANCHOR_UNIQUE/' \
    "${prefix}.splice_sites.bed" | \
    "${MICROMAMBA}" run -p "${ENV_PATH}" maxlength.py 100000 > "${prefix}.txt"

awk -v OFS="\t" '{print $1,$2,$3,$6,$5,$4}' \
    "${prefix}.txt" > "../${prefix}.find_circ.bed"

if [ ! -s "../${prefix}.find_circ.bed" ]; then
    echo "[ERROR] find_circ produced an empty BED: ${prefix}.find_circ.bed" >&2
    exit 1
fi

rm -f *.bam *.bai *.fastq *.fa *.log *.bed *.txt

echo "Done for ${sample}, final result should be ${prefix}.find_circ.bed"
echo "End find_circ for ${sample} at $(date)"
