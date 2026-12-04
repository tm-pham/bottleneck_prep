#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# scan_pileup.sh
#
# Reads a whole-genome pileup for one donor-recipient pair on stdin, one line
# per covered position, as written by
#
#   bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD\t%ADF\t%ADR]\n'
#
# with the donor BAM first and the recipient BAM second, and writes two files:
#
#   COUNTS_OUT  candidate positions: those where the MINOR allele (the
#               second most common base, so a reference allele surviving at a
#               fixed difference counts too) has >= MIN_ALT reads and makes up
#               >= MIN_AF of the depth, in the donor OR the recipient. Same
#               columns as before, so bin/build_bb_table.R reads it unchanged.
#
#   HIST_OUT    the minor-allele-depth distribution: for each host, the number of
#               positions OUTSIDE the mask with depth d and minor-allele count
#               k. Every position is counted, whatever the minor reads are:
#               almost all are sequencing/mapping error, because almost every
#               position in an Mtb genome is truly monomorphic, but real iSNVs
#               are in here too. Nothing here decides which is which --
#               R/calibrate_floor.R fits the error model from this, truncating
#               the fit so real variants stay out of it.
#
# The pre-filter is not a variant call. It only has to sit below any floor
# that will be applied in R, so that nothing R could call is missing here.
#
# Usage:
#   ... | scan_pileup.sh PAIR_ID DONOR_ID RECIPIENT_ID MASK_BED MIN_ALT MIN_AF \
#                        COUNTS_OUT HIST_OUT
#
# MASK_BED may be gzipped. BED intervals are (start, end], as everywhere else
# in this pipeline. Plain POSIX awk, no gawk extensions.
# ------------------------------------------------------------------------------
set -euo pipefail

if [ "$#" -ne 8 ]; then
  echo "usage: scan_pileup.sh PAIR_ID DONOR_ID RECIPIENT_ID MASK_BED MIN_ALT MIN_AF COUNTS_OUT HIST_OUT < query.tsv" >&2
  exit 1
fi
pair_id=$1; donor_id=$2; recipient_id=$3; mask=$4
min_alt=$5; min_af=$6; counts_out=$7; hist_out=$8

# Sorted by chrom then start: the mask lookup below walks it with a pointer.
bed=$(mktemp)
raw=$(mktemp)
trap 'rm -f "$bed" "$raw"' EXIT

# Decompress on its own line, so a missing, unreadable or truncated mask fails
# here instead of silently yielding an empty BED. That failure mode masks
# nothing, which inflates the fitted floor and quietly stops real iSNVs being
# called -- with nothing in the log to say so.
[ -r "$mask" ] || { echo "scan_pileup.sh: mask BED not readable: $mask" >&2; exit 1; }
case "$mask" in
  *.gz) gzip -t "$mask" 2>/dev/null ||
          { echo "scan_pileup.sh: mask BED is not valid gzip (truncated?): $mask" >&2; exit 1; } ;;
esac
gzip -cdf "$mask" > "$raw" ||
  { echo "scan_pileup.sh: cannot decompress mask BED: $mask" >&2; exit 1; }

# Only grep's exit 1 is tolerated, and only here: it means the mask held no
# region lines, which is legitimate but worth saying out loud.
grep -v -E '^(#|track|browser)' "$raw" | sort -k1,1 -k2,2n > "$bed" || true
if [ ! -s "$bed" ]; then
  echo "scan_pileup.sh: WARNING mask BED $mask contains no regions; nothing will be masked" >&2
fi

awk -F'\t' -v OFS='\t' \
    -v pair="$pair_id" -v donor="$donor_id" -v recip="$recipient_id" \
    -v bed="$bed" -v min_alt="$min_alt" -v min_af="$min_af" \
    -v counts="$counts_out" -v hist="$hist_out" '

# Depth and minor-allele count of one AD field ("ref,alt1,alt2,...").
# Results go to the globals DEP and MINOR: awk functions return one value.
function scan(ad,    a, n, i, v, top, second) {
  n = split(ad, a, ",")
  DEP = 0; top = 0; second = 0
  for (i = 1; i <= n; i++) {
    v = (a[i] == ".") ? 0 : a[i] + 0
    DEP += v
    if (v > top) { second = top; top = v } else if (v > second) second = v
  }
  MINOR = second
}

function passes(k, n) { return n > 0 && k >= min_alt && k >= min_af * n }

BEGIN {
  while ((getline line < bed) > 0) {
    split(line, f, "\t")
    c = f[1]; nb[c]++
    bs[c, nb[c]] = f[2] + 0
    be[c, nb[c]] = f[3] + 0
  }
  close(bed)
  print "pair_id", "chrom", "pos", "ref", "alts",
        "donor_AD", "donor_ADF", "donor_ADR",
        "recipient_AD", "recipient_ADF", "recipient_ADR" > counts
  min_alt += 0; min_af += 0
}

{
  chrom = $1; pos = $2 + 0

  # Mask lookup. Positions arrive sorted within a chromosome, so the pointer
  # only ever moves forward: skip intervals that end before pos, then pos is
  # masked iff the first remaining interval starts before it.
  if (chrom != cur) { cur = chrom; p = 1; n_iv = (chrom in nb) ? nb[chrom] : 0 }
  while (p <= n_iv && be[chrom, p] < pos) p++
  masked = (p <= n_iv && bs[chrom, p] < pos)

  scan($5); dd = DEP; dm = MINOR
  scan($8); rd = DEP; rm = MINOR

  if (!masked) {
    if (dd > 0) H["donor" SUBSEP dd SUBSEP dm]++
    if (rd > 0) H["recipient" SUBSEP rd SUBSEP rm]++
  }
  if (passes(dm, dd) || passes(rm, rd)) print pair, $0 > counts
}

END {
  print "pair_id", "sample_id", "role", "depth", "minor", "n_positions" > hist
  for (k in H) {
    split(k, f, SUBSEP)
    print pair, (f[1] == "donor" ? donor : recip), f[1], f[2], f[3], H[k] > hist
  }
}
' -
