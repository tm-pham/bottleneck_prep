# ------------------------------------------------------------------------------
# run_vb_sweep.R
#
# ViralBottleneck across the site-filter grid, as the external cross-check on
# the in-house estimator. Long-running: queue it, do not wait on it.
#
#   cd R && nohup Rscript run_vb_sweep.R > ../results/sweep_vb/run.log 2>&1 &
#
# Why this is a separate script from the nb_fit_bb grid, and why NBMAX is 400
# here while nb_fit_bb searches to 1000.
#
# Measured costs, not modelled ones. A pooled run on 7628 sites takes 7.4s at
# Nbmax 50, 17.5s at 100 and 56.3s at 200, so the bound's exponent is about
# 1.6, not the 1.5 first assumed and not quite quadratic. Worse, per-pair mode
# pays that cost once per pair rather than once per run: the cheapest cell in
# this whole grid, 24 pairs holding 4 to 19 sites each, took 14.6 minutes at
# Nbmax 1000. Cost is driven by the bound, barely by the site count.
#
# At 1000 the full grid is around ten hours and at risk of not finishing. At
# 400 it is about two, and nothing is lost: the largest bounded per-pair
# estimate anywhere in the in-house fits is 340, and a pair needing more than
# 400 is unbounded in substance, which the at_bound column records.
#
# ViralBottleneck returns no likelihood profile, so at_bound is the only
# identifiability signal available here and it is the weak one. nb_fit_bb's
# profile test, which flagged 13 unbounded pairs in the cluster-blocked fit
# where an argmax test saw 3, remains the reference. This script is the
# external cross-check on the point estimates, nothing more.
#
# Each cell is appended to the TSV as soon as it finishes, so a run that is
# interrupted still leaves every completed cell on disk and can be resumed by
# deleting nothing and re-running with SKIP_DONE = TRUE.
#
# The grid skips frequency cells that cannot differ. ViralBottleneck thresholds
# on the MINOR allele frequency, so a caller-side max_donor_af above
# 1 - variant_calling is inert: at variant_calling 0.05 the package already
# cuts at 0.95 and asking for 0.95 or 1 gives the same site set.
# ------------------------------------------------------------------------------

setwd("/Users/tm-pham/academia/bottleneck_prep/R")
estimate_r <- "/Users/tm-pham/academia/UoU/EvoEpidemiology/TB_transmission_bottleneck/code/simulation/R/estimate.R"
for (f in c("as_bb_input.R", "viralbottleneck.R", "site_breakdown.R",
            "qc_filters.R", "sweep_viralbottleneck.R",
            "calibrate_floor.R")) source(f)                # call_sites()
source(estimate_r)

OUT       <- "../results/sweep_vb"
NBMAX     <- 400
SKIP_DONE <- TRUE
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
tsv <- file.path(OUT, "vb_grid.tsv")

sites <- read_bb_sites("../results/bb_sites.tsv")

# ---- the grid ----------------------------------------------------------------
grid <- do.call(rbind, lapply(c(0.01, 0.02, 0.05, 0.10), function(vc)
  do.call(rbind, lapply(c(1, 0.95), function(mx) {
    if (mx > 1 - vc && mx < 1) return(NULL)        # inert, see header
    do.call(rbind, lapply(c(0, 0.10), function(st)
      do.call(rbind, lapply(c(Inf, 5), function(k)
        data.frame(vc = vc, max_donor_af = mx, strand = st, recur_k = k)))))
  }))))
grid <- grid[order(grid$vc, grid$max_donor_af, grid$strand, grid$recur_k), ]
grid$cell <- sprintf("vc%.3f_maf%.2f_sb%.2f_k%s", grid$vc, grid$max_donor_af,
                     grid$strand, ifelse(is.infinite(grid$recur_k), "off", grid$recur_k))

done <- if (SKIP_DONE && file.exists(tsv)) unique(read.delim(tsv)$cell) else character(0)
message(sprintf("%d cells, %d already done, %d to run", nrow(grid), length(done),
                sum(!grid$cell %in% done)))

# ---- one cell ----------------------------------------------------------------
# Pooled and per-pair, both at the same filter setting. A per-pair estimate
# equal to NBMAX is on the search bound and is not an estimate; see the header.
run_cell <- function(g) {
  a <- list(verbose = FALSE, af_range = c(g$vc, 1 - g$vc))
  if (g$strand > 0)            a$min_weaker_strand_frac <- g$strand
  if (is.finite(g$recur_k)) { a$drop_recurrent <- TRUE; a$recurrent_min_pairs <- g$recur_k }
  s <- do.call(qc_sites, c(list(sites), a))
  # No called_in_* column comes out of the pipeline; call at this cell's own
  # variant_calling threshold so the gate and the estimate agree.
  s <- call_sites(s, g$vc)

  out <- lapply(c(TRUE, FALSE), function(pooled) {
    t0 <- Sys.time()
    r <- tryCatch(
      vb_run_quiet(s, variant_calling = g$vc, pooled = pooled, Nbmax = NBMAX,
                   max_donor_af = g$max_donor_af),
      error = function(e) NULL)
    if (is.null(r)) return(NULL)
    data.frame(cell = g$cell, vc = g$vc, max_donor_af = g$max_donor_af,
               strand = g$strand,
               recur_k = ifelse(is.infinite(g$recur_k), NA_integer_, g$recur_k),
               mode = if (pooled) "pooled" else "per_pair",
               pair_id = r$pair_id,
               nb = r$transmission_bottleneck_size,
               ci_low = r$CI_low, ci_high = r$CI_high,
               n_sites_used = r$n_sites_used,
               at_bound = r$transmission_bottleneck_size >= NBMAX,
               mins = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

# ---- loop --------------------------------------------------------------------
for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  if (g$cell %in% done) { message(sprintf("[%2d/%2d] skip %s", i, nrow(grid), g$cell)); next }
  message(sprintf("[%2d/%2d] %s  %s", i, nrow(grid), g$cell, format(Sys.time(), "%H:%M")))
  res <- try(run_cell(g), silent = TRUE)
  if (inherits(res, "try-error") || is.null(res)) {
    message("         FAILED: ", if (inherits(res, "try-error")) conditionMessage(attr(res, "condition")) else "no result")
    next
  }
  write.table(res, tsv, sep = "\t", quote = FALSE, row.names = FALSE,
              col.names = !file.exists(tsv), append = file.exists(tsv))
  p <- res[res$mode == "pooled", ]
  message(sprintf("         pooled Nb=%s [%s, %s]  sites=%s  %s pairs on bound  %.1f min",
                  p$nb[1], p$ci_low[1], p$ci_high[1], p$n_sites_used[1],
                  sum(res$at_bound[res$mode == "per_pair"], na.rm = TRUE), sum(res$mins)))
}
message("done: ", tsv)
