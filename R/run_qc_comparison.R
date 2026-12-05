# ------------------------------------------------------------------------------
# run_qc_comparison.R
#
# Compares bottleneck estimates with and without the two candidate exclusions,
# entirely in R. Nothing here changes the pipeline: bb_sites.tsv already carries
# every site and every pair, because the pipeline flags rather than drops.
#
# Once a configuration is settled, promote it:
#   <out_dir>/qc_mask.bed    ->  assets/, then params.mask_bed (or a second mask param)
#   exclude_pairs            ->  an `exclude` column in assets/pairs_colangeli.tsv
# Both reruns hit only BUILD_BB_TABLE under -resume; the per-pair counting stays cached.
#
#   Rscript run_qc_comparison.R
# ------------------------------------------------------------------------------

estimate_r <- "/Users/tm-pham/academia/UoU/EvoEpidemiology/TB_transmission_bottleneck/code/simulation/R/estimate.R"

# Output folder, defined once so a re-run can be redirected in one line.
# results/qc holds the first pass. results/qc_v2 is the same five
# configurations re-fitted after three corrections: the recurrence rule is now
# leave-one-pair-out, the Nb grid reaches 1000 instead of 200, and a pair whose
# argmax lands on the last grid point is reported as censored rather than as an
# estimate. Keep both so the two can be compared.
out_dir <- "../results/qc_v2"

source("as_bb_input.R")
source("calibrate_floor.R")              # call_sites()
source("viralbottleneck.R")
source("site_breakdown.R")
source("qc_filters.R")
source("sweep_viralbottleneck.R")       # palette and theme, reused by the figures
source("plot_qc_comparison.R")
source(estimate_r)                      # fit_bb(), summarise_fit()

sites <- read_bb_sites("../results/bb_sites.tsv")
# The pipeline no longer calls variants, so the table arrives without
# called_in_donor / called_in_recipient and everything downstream that gates on
# a donor call would stop. Call them here at the flat default; the threshold
# sweep in section 4 varies the censoring threshold, not this gate.
sites <- call_sites(sites, 0.01)

# ---- 1. what the recurrence diagnostic says ----------------------------------
bd <- site_breakdown(sites)
print_site_breakdown(bd)

# ---- 2. derive a candidate region mask, and look at it before using it -------
# merge_gap joins nearby recurrent positions into one region: masking a window
# is the mechanism-based claim (the window is unmappable), masking bare
# positions is not. merge_gap = 0 masks only the positions themselves.
hot <- recurrent_regions(sites, min_pairs = 5, merge_gap = 500)
cat(sprintf("\n%d candidate mask regions, %d bp, covering %d recurrent positions\n",
            nrow(hot), sum(hot$end - hot$start), sum(hot$n_positions)))
print(head(hot, 10), row.names = FALSE)

# ---- 3. compare configurations, with figures ---------------------------------
# Each row is one setting of the switches. "none" is the current analysis.
# plot_qc() writes both figures and the tables behind them; use
# write_qc_comparison() instead if you want the numbers without ggplot2.
cfg <- qc_config_default(hot, exclude_pairs = "COL_006")
set.seed(1)                              # the bootstrap resamples pairs
out <- plot_qc(sites, cfg, mask_bed = hot, exclude_pairs = "COL_006",
               out_dir = out_dir, boot = TRUE, B = 2000)
write_mask_bed(hot[, c("chrom", "start", "end")], file.path(out_dir, "qc_mask.bed"))
cat("\n== estimate by configuration ==\n")
print(out$cmp, row.names = FALSE)

# ---- 4. threshold sweeps -----------------------------------------------------
# Two thresholds were chosen by hand and both deserve a sensitivity check: the
# recurrence cutoff k, and the variant-calling threshold.
sweeps <- plot_qc_sweeps(sites, mask_bed = hot, exclude_pairs = "COL_006",
                         out_dir = out_dir)
cat("\n== recurrence threshold k ==\n")
print(sweeps$recurrence[, c("config", "n_sites", "nb", "nb_pair_median")],
      row.names = FALSE)
cat("\n== variant-calling threshold ==\n")
th <- sweeps$threshold
th$config <- gsub("\n", " ", th$config)
print(th[, c("config", "threshold", "n_sites", "nb", "nb_pair_median")], row.names = FALSE)

# ---- 5. linkage ---------------------------------------------------------------
# Mtb does not recombine, so the sites separating two strains in a host are one
# observation about the bottleneck, not many. The site-wise likelihood credits
# one draw per site, which is what produced the zero-width profile intervals.
lk <- plot_qc_linkage(sites, cfg, out_dir = out_dir, B = 2000)
cat("\n== estimate by linkage assumption ==\n")
tab <- lk$linkage
tab$config <- gsub("\n", " ", tab$config)
tab$interval <- sprintf("[%g, %g]", tab$boot_lo, tab$boot_hi)
print(tab[, c("config", "linkage", "n_sites", "n_blocks", "nb", "interval")],
      row.names = FALSE)

cat("\nIntervals above are the pair-level bootstrap, not the profile likelihood.\n")
cat("The profile interval conditions on one shared Nb and collapses to a point.\n")
