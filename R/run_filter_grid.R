# ------------------------------------------------------------------------------
# run_filter_grid.R
#
# Task C: the crossed filter grid, fitted with the in-house beta-binomial
# likelihood (nb_fit_bb) rather than ViralBottleneck. Two reasons for using
# this path as the primary one:
#
#   * it reports identifiability from the profile likelihood (ll_margin = 1.92),
#     so a pair that fails to bound Nb from above is marked rather than
#     reported as an estimate. ViralBottleneck exposes no profile, so the
#     companion sweep in results/sweep_vb can only use the much weaker test of
#     whether the argmax landed on the search bound.
#   * it can block sites by clone, which is the linkage axis below. Mtb does
#     not recombine, so the site-wise fit credits one independent draw per
#     site and overstates precision. Both bounds are reported, never one alone.
#
# Four axes crossed:
#   max_donor_af  1.00 0.99 0.95 0.75 0.50     (donor frequency window)
#   strand        0 0.05 0.10 0.20             (weaker-strand fraction, donor)
#   recurrence    off, >= 5 pairs, >= 10 pairs  (leave-one-pair-out)
#   threshold T   0.005 0.01 0.02 0.05          (variant calling)
# times three linkage assumptions = 720 fits.
#
# All pairs are kept. The mixed-pair exclusion (COL_006) is a separate question
# already covered in results/qc_v2, and folding it in here would confound the
# filter axes with a pair-level decision.
#
# Appends each fit to the output as it finishes, so an interrupted run resumes.
#
#   Rscript run_filter_grid.R
# ------------------------------------------------------------------------------

estimate_r <- "/Users/tm-pham/academia/UoU/EvoEpidemiology/TB_transmission_bottleneck/code/simulation/R/estimate.R"

OUT  <- "../results/filter_grid"
FILE <- file.path(OUT, "grid.tsv")
B    <- 1000          # pair-level bootstrap draws; the profile CI collapses
SKIP_DONE <- TRUE

source("as_bb_input.R")
source("calibrate_floor.R")              # call_sites()
source("viralbottleneck.R")
source("qc_filters.R")
source(estimate_r)

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
sites <- read_bb_sites("../results/bb_sites.tsv")

MAF    <- c(1.00, 0.99, 0.95, 0.75, 0.50)
STRAND <- c(0, 0.05, 0.10, 0.20)
RECUR  <- c(NA, 5, 10)
THRESH <- c(0.005, 0.01, 0.02, 0.05)
BLOCKS <- c("none", "cluster", "pair")

done <- character(0)
if (SKIP_DONE && file.exists(FILE)) {
  old  <- read.delim(FILE, stringsAsFactors = FALSE)
  done <- paste(old$cell, old$blocks)
  cat(sprintf("resuming: %d fits already present\n", length(done)))
}

hdr <- !file.exists(FILE)
con <- file(FILE, open = "a")
t0  <- Sys.time()
i   <- 0L
ncell <- length(MAF) * length(STRAND) * length(RECUR)

for (mx in MAF) for (sb in STRAND) for (k in RECUR) {
  i <- i + 1L
  tag <- sprintf("maf%.2f_sb%.2f_k%s", mx, sb, if (is.na(k)) "off" else k)

  # The frequency window is applied by nb_fit_bb, not here; qc_sites uses
  # af_range only to define the band the recurrence count is taken over, so it
  # has to match the cell's own window or the rule would be scored against a
  # band the analysis never uses.
  qc <- qc_sites(sites,
                 # Off explicitly: this grid sweeps the count-based rule, so the
                 # shipped region mask would be a constant applied on top of
                 # every cell and would make these numbers incomparable with
                 # the ones already in results/filter_grid.
                 mask_bed            = NULL,
                 declust_bp          = 0,
                 drop_recurrent      = !is.na(k),
                 recurrent_min_pairs = if (is.na(k)) 5 else k,
                 af_range            = c(0.05, mx),
                 min_weaker_strand_frac = sb,
                 verbose = FALSE)

  for (TT in THRESH) for (blk in BLOCKS) {
    cell <- sprintf("%s_T%.3f", tag, TT)
    if (paste(cell, blk) %in% done) next
    s <- Sys.time()
    # Called at this cell's own threshold: the pipeline writes no
    # called_in_donor column, and fixing the gate at one threshold while
    # sweeping T would confound the two.
    r <- nb_fit_bb(call_sites(qc, TT), T = TT, max_donor_af = mx, blocks = blk,
                   boot = TRUE, B = B)
    row <- data.frame(cell = cell, max_donor_af = mx, strand = sb,
                      recur_k = k, threshold = TT,
                      r[setdiff(names(r), "nb_pair")],
                      secs = round(as.numeric(difftime(Sys.time(), s, units = "secs")), 1))
    write.table(row, con, sep = "\t", row.names = FALSE, col.names = hdr, quote = FALSE)
    hdr <- FALSE
    flush(con)
  }
  cat(sprintf("[%2d/%d] %-24s  sites=%-6d  %.1f min elapsed\n",
              i, ncell, tag, nrow(qc),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
close(con)
cat(sprintf("done: %s  (%.1f min)\n", FILE,
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
