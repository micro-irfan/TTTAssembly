#!/usr/bin/env bash
# Downsample a FASTQ (rasusa) or BAM (samtools) to one or more target coverages.
#
#   FASTQ (.fastq / .fq, optionally .gz) -> rasusa reads --coverage <target> --genome-size <g>
#       rasusa counts bases itself, so the output hits the target base coverage; -c is optional
#       (only used to skip targets that are >= the current coverage).
#   BAM -> samtools view --subsample <target/current>
#       samtools keeps a fraction of reads, so it needs the current coverage. Pass -c, or leave
#       it out and the script works it out as total bases / genome size (one extra full pass over
#       the BAM — slow for a large file). Subsampling is by read, so output coverage is approximate.
#
# Usage:
#   supplementary/downsample_reads.sh -t <target_cov[,target_cov...]> \
#       -i <reads.bam|reads.fastq[.gz]> -o <out_dir> \
#       [-c current_cov] [-g genome_size] [-s seed] [-@ threads]
#
#   -g  haploid genome size: plain bp or with k/m/g suffix (e.g. 3100000000, 3.1g, 5m).
#       Default: 3.1g (human).
#
# Examples:
#   supplementary/downsample_reads.sh -t 45 -i HG002.fastq.gz -o downsampled
#   supplementary/downsample_reads.sh -t 20,30,40 -i HG002.bam -o downsampled -c 62 -@ 16
#   supplementary/downsample_reads.sh -t 50 -i ecoli.fastq -o downsampled -g 5m
#
# Output: <out_dir>/<input basename>.<target>x.<same extension as input>
# Needs: rasusa for FASTQ; samtools >= 1.16 (for --subsample) for BAM.
set -euo pipefail

usage() {
    sed -n '2,27p' "$0" | sed 's/^# \{0,1\}//'
    exit "${1:-0}"
}

CURRENT=""
TARGETS=""
INPUT=""
OUT_DIR=""
GENOME_SIZE="3.1g"
SEED=42
THREADS=4

while getopts ":c:t:i:o:g:s:@:h" opt; do
    case "${opt}" in
        c) CURRENT="${OPTARG}" ;;
        t) TARGETS="${OPTARG}" ;;
        i) INPUT="${OPTARG}" ;;
        o) OUT_DIR="${OPTARG}" ;;
        g) GENOME_SIZE="${OPTARG}" ;;
        s) SEED="${OPTARG}" ;;
        @) THREADS="${OPTARG}" ;;
        h) usage 0 ;;
        :) echo "ERROR: -${OPTARG} needs a value" >&2; usage 1 ;;
        *) echo "ERROR: unknown option -${OPTARG}" >&2; usage 1 ;;
    esac
done

# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------
[[ -n "${TARGETS}" && -n "${INPUT}" && -n "${OUT_DIR}" ]] || {
    echo "ERROR: -t, -i and -o are required" >&2
    usage 1
}
[[ -f "${INPUT}" ]] || { echo "ERROR: input not found: ${INPUT}" >&2; exit 1; }

is_number() { [[ "$1" =~ ^[0-9]+([.][0-9]+)?$ ]]; }

# Genome size -> integer bp. Accepts 3100000000, 3.1g, 3.1gb, 5m, 500k (case-insensitive).
GSIZE_BP="$(awk -v g="${GENOME_SIZE}" 'BEGIN {
    g = tolower(g); sub(/b$/, "", g)
    mult = 1
    if (g ~ /k$/) { mult = 1e3 } else if (g ~ /m$/) { mult = 1e6 } else if (g ~ /g$/) { mult = 1e9 }
    sub(/[kmg]$/, "", g)
    if (g !~ /^[0-9]+(\.[0-9]+)?$/) exit 1
    printf "%.0f", g * mult
}')" || { echo "ERROR: -g must be a size like 3100000000, 3.1g or 5m — got '${GENOME_SIZE}'" >&2; exit 1; }
[[ "${GSIZE_BP}" -gt 0 ]] || { echo "ERROR: -g must be > 0" >&2; exit 1; }

if [[ -n "${CURRENT}" ]]; then
    is_number "${CURRENT}" || { echo "ERROR: -c must be a number, got '${CURRENT}'" >&2; exit 1; }
fi

case "${INPUT}" in
    *.bam)                            TYPE=bam;   EXT=bam ;;
    *.fastq.gz|*.fq.gz)               TYPE=fastq; EXT=fastq.gz ;;
    *.fastq|*.fq)                     TYPE=fastq; EXT=fastq ;;
    *) echo "ERROR: input must be .bam, .fastq, .fq, .fastq.gz or .fq.gz: ${INPUT}" >&2; exit 1 ;;
esac

if [[ "${TYPE}" == fastq ]]; then
    command -v rasusa >/dev/null 2>&1 || { echo "ERROR: rasusa not found on PATH" >&2; exit 1; }
else
    command -v samtools >/dev/null 2>&1 || { echo "ERROR: samtools not found on PATH" >&2; exit 1; }
fi

IFS=',' read -r -a TARGET_LIST <<< "${TARGETS// /}"
for target in "${TARGET_LIST[@]}"; do
    is_number "${target}" || { echo "ERROR: target coverage must be a number, got '${target}'" >&2; exit 1; }
done

BASE="$(basename "${INPUT}")"
BASE="${BASE%.gz}"
BASE="${BASE%.*}"          # strip .bam / .fastq / .fq

mkdir -p "${OUT_DIR}"

# ---------------------------------------------------------------------------
# BAM without -c: work out current coverage = total bases / genome size.
# Primary reads only (-F 0x900 drops secondary/supplementary, which would double-count bases).
# ---------------------------------------------------------------------------
if [[ "${TYPE}" == bam && -z "${CURRENT}" ]]; then
    echo "[$(date '+%F %T')] -c not given: counting bases in ${INPUT} to estimate coverage (full pass)..."
    total_bp="$(samtools view -@ "${THREADS}" -F 0x900 "${INPUT}" | awk '{ s += length($10) } END { printf "%.0f", s }')"
    CURRENT="$(awk -v b="${total_bp}" -v g="${GSIZE_BP}" 'BEGIN { printf "%.2f", b / g }')"
    echo "[$(date '+%F %T')] ${total_bp} bp / ${GSIZE_BP} bp genome = ${CURRENT}x"
fi

# ---------------------------------------------------------------------------
# Downsample once per target coverage
# ---------------------------------------------------------------------------
for target in "${TARGET_LIST[@]}"; do
    # awk for float maths — bash only does integers
    if [[ -n "${CURRENT}" ]] && awk -v t="${target}" -v c="${CURRENT}" 'BEGIN { exit !(t >= c) }'; then
        echo "WARN: target ${target}x >= current ${CURRENT}x — skipping (nothing to downsample)" >&2
        continue
    fi
    out="${OUT_DIR}/${BASE}.${target}x.${EXT}"

    if [[ "${TYPE}" == fastq ]]; then
        echo "[$(date '+%F %T')] ${INPUT} -> ${target}x of ${GSIZE_BP} bp (seed ${SEED}) -> ${out}"
        # rasusa picks output compression from the output file extension (.gz -> gzip)
        rasusa reads --coverage "${target}" --genome-size "${GSIZE_BP}" --seed "${SEED}" \
            --output "${out}" "${INPUT}"
    else
        frac="$(awk -v t="${target}" -v c="${CURRENT}" 'BEGIN { printf "%.6f", t / c }')"
        echo "[$(date '+%F %T')] ${INPUT}: ${CURRENT}x -> ${target}x (fraction ${frac}, seed ${SEED}) -> ${out}"
        samtools view -b -@ "${THREADS}" \
            --subsample "${frac}" --subsample-seed "${SEED}" \
            -o "${out}" "${INPUT}"
    fi

    [[ -s "${out}" ]] || { echo "ERROR: ${out} is empty" >&2; exit 1; }
done

echo "[$(date '+%F %T')] Done. Outputs in ${OUT_DIR}/"
