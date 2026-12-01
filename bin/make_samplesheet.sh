#!/usr/bin/env bash
# Build a bottleneck_prep samplesheet from an mtb-call2 results directory.
#
#   bin/make_samplesheet.sh /path/to/mtb-call2/results > samplesheet.tsv
#
# Expects mtb-call2's layout: results/<batch>/<sample>/bams/
# and that BAM publishing was switched on in mtb-call2 (see README.md).
# Only BAMs are needed: the pipeline no longer uses LoFreq VCFs.
set -euo pipefail
results=${1:?usage: make_samplesheet.sh <mtb-call2 results dir>}

printf 'sample_id\tbam\n'
for dir in "$results"/*/*/; do
  sample=$(basename "$dir")
  bam=$(ls "$dir"bams/"${sample}"_filtered.bam 2>/dev/null || ls "$dir"bams/"${sample}"_merged_mrkdup.bam 2>/dev/null || true)
  if [[ -z "$bam" ]]; then
    echo "WARNING: skipping $sample (no BAM)" >&2
    continue
  fi
  if [[ ! -e "$bam.bai" ]]; then
    echo "WARNING: $sample has no index $bam.bai (samtools index it before running)" >&2
  fi
  printf '%s\t%s\n' "$sample" "$(realpath "$bam")"
done
