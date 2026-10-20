#!/usr/bin/env bash
# Screening summary for mtb-call2 output — Phase 3.4 of docs/chpc_runbook.md
#
#   bash screen_samples.sh [results_dir] [accession_list] > screening_summary.tsv
#
# Defaults to $S/mtb_results/results/colangeli and $S/inputs/srr.txt (needs env.sh sourced).
#
# One row per sample:
#   sample            SRR accession
#   pct_mtbc          % of reads in the M. tuberculosis COMPLEX clade (Kraken rank G1)
#   pct_genus         % in genus Mycobacterium (rank G) -- sanity check on pct_mtbc
#   pct_unclass       % unclassified — high values suggest a problem even if pct_mtb looks ok
#   strain            TB-Profiler main lineage call
#   n_main_lineages   distinct top-level lineages seen (>1 = possible mixed infection)
#   dr                TB-Profiler drug-resistance summary
#   tbp_depth         TB-Profiler median depth over its target genes
#   mean_cov          Picard MEAN_COVERAGE, genome-wide
#   median_cov        Picard MEDIAN_COVERAGE
#   pct_10x           fraction of the genome at >=10x
#   dup_pct           PCT_EXC_DUPE — PCR duplicates excluded
#
# Reference points for Colangeli: the paper reports ~498x mean (Suppl. Table 1);
# Walter 2025's reanalysis reports median 447x; and Colangeli found 0/48 mixed
# infections, so n_main_lineages > 1 contradicts the published analysis and is worth
# investigating rather than quietly dropping.

set -u

RES=${1:-${S:?set S or pass results dir}/mtb_results/results/colangeli}
LIST=${2:-${S}/inputs/srr.txt}

printf 'sample\tpct_mtbc\tpct_genus\tpct_unclass\tstrain\tn_main_lineages\tdr\ttbp_depth\tmean_cov\tmedian_cov\tpct_10x\tdup_pct\n'

while read -r s; do
  [ -z "$s" ] && continue
  d=$RES/$s

  kr=$d/kraken/${s}_kraken.report
  cv=$d/stats/${s}_coverage_stats.txt
  ln=$d/stats/${s}_lineageSpo_gatk.csv

  pct_mtbc=NA; pct_genus=NA; pct_unc=NA
  if [ -s "$kr" ]; then
    # Use the MTBC node (rank G1), NOT the species node. Kraken cannot resolve most
    # reads below the complex -- MTBC members are near-identical -- so the species-level
    # "Mycobacterium tuberculosis" line holds only directly-assigned reads (~3-4%) and
    # badly understates the true fraction (~95%).
    pct_mtbc=$(awk -F'\t' '$4=="G1" && $6 ~ /Mycobacterium tuberculosis complex[ ]*$/ {gsub(/ /,"",$1); print $1; exit}' "$kr")
    pct_genus=$(awk -F'\t' '$4=="G"  && $6 ~ /Mycobacterium[ ]*$/ {gsub(/ /,"",$1); print $1; exit}' "$kr")
    pct_unc=$(awk -F'\t' '$6 ~ /unclassified/ {gsub(/ /,"",$1); print $1; exit}' "$kr")
    : "${pct_mtbc:=NA}"; : "${pct_genus:=NA}"; : "${pct_unc:=NA}"
  fi

  strain=NA; nmain=NA; dr=NA; tdep=NA
  if [ -s "$ln" ]; then
    IFS='|' read -r strain dr tdep nmain < <(
      awk -F, '
        /^Strain,/          {s=$2}
        /^Drug-resistance,/ {d=$2}
        /^Median Depth,/    {m=$2}
        /^lineage[0-9]/     {split($1,a,"."); L[a[1]]=1}
        END {n=0; for(k in L) n++;
             printf "%s|%s|%s|%d\n", (s?s:"NA"), (d?d:"NA"), (m?m:"NA"), n}' "$ln")
  fi

  mean=NA; med=NA; p10=NA; dup=NA
  if [ -s "$cv" ]; then
    IFS=' ' read -r mean med p10 dup < <(
      awk '/^## METRICS CLASS/{getline; getline;
           printf "%.1f %s %.4f %.4f\n", $2, $4, $16, $8}' "$cv")
  fi

  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$s" "$pct_mtbc" "$pct_genus" "$pct_unc" "$strain" "$nmain" "$dr" "$tdep" "$mean" "$med" "$p10" "$dup"
done < "$LIST"
