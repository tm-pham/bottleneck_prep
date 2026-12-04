# ------------------------------------------------------------------------------
# as_bb_input.R
#
# Turns the pipeline output (bb_sites.tsv) into the data frame that
# code/simulation/R/estimate.R::fit_bb() expects: columns pair, nu_D, k_R, n_R.
#
# All analysis choices live here, as arguments, so they can be swept without
# re-running Nextflow:
#
#   min_donor_af / max_donor_af   which donor iSNVs count as "polymorphic"
#   censor, T                     how a recipient count becomes "not detected"
#                                 (k_R = 0), which fit_bb()'s threshold
#                                 correction then accounts for:
#       censor = "flat" (default)   counts with k/n < T are zeroed: one
#                                   frequency at every depth, the standard
#                                   approach. Pass the SAME T to fit_bb().
#       censor = "floor"            counts below recipient_k_min (from
#                                   call_sites() with a calibrated floor) are
#                                   zeroed, and the limit is written out as
#                                   k_min_R. fit_bb() picks that column up by
#                                   itself; leave its T at 0.
#   min_depth                     required in BOTH donor and recipient; sites
#                                 failing it are dropped, not recorded as zero
#   exclude_pe_ppe                drop sites flagged by the PE/PPE mask
#   require_donor_call            TRUE = sites must be called in the donor
#                                 (the Sobel Leonard definition). Recipient-only
#                                 variants are de novo / not informative here.
#                                 Calls come from call_sites() in
#                                 calibrate_floor.R: the pipeline no longer
#                                 runs a variant caller.
#
# Usage:
#   source("code/simulation/R/estimate.R")
#   source("code/bottleneck_prep/R/as_bb_input.R")
#   source("code/bottleneck_prep/R/calibrate_floor.R")
#   sites <- read_bb_sites("path/to/results/bb_sites.tsv")
#
#   # default: flat frequency threshold on both sides
#   sites <- call_sites(sites, 0.02)            # donor calls at >= 2%
#   dat   <- as_bb_input(sites, T = 0.02)       # recipient censored below 2%
#   fit   <- fit_bb(dat, T = 0.02)              # the SAME T
#
#   # option: calibrated floor on both sides
#   fl    <- calibrate_floor(read_minor_hist("path/to/results/minor_hist.tsv"))
#   sites <- call_sites(sites, fl)
#   dat   <- as_bb_input(sites, censor = "floor")
#   fit   <- fit_bb(dat)                        # uses dat$k_min_R; T stays 0
#   summarise_fit(fit)
# ------------------------------------------------------------------------------

# Columns bin/build_bb_table.R writes into bb_pair_summary.tsv to record the
# settings a results/ directory was produced under.
# Donor frequency window, used as one value across this project: 0.1 to 0.89,
# the non-fixed definition in Garcia-Marin et al. 2026. They report false
# positives reaching AF 0.85 against a common reference, so the wider windows
# used here before (0.01-0.99 and 0.05-0.95) ran further into the range where
# a call cannot be trusted. docs/details.md, "Threshold decisions".
DONOR_AF_WINDOW <- c(0.1, 0.89)

BB_PROV_COLS <- c("mask_file", "mask_md5", "mask_regions",
                  "prefilter_min_alt", "prefilter_min_af", "min_mapq", "min_baseq")

# The run settings carried by a sites table, or NULL for a table written before
# they were recorded. Use it to report what a results/ directory came from.
bb_provenance <- function(x) attr(x, "bb_provenance")

bb_provenance_from_summary <- function(s) {
  have <- intersect(BB_PROV_COLS, names(s))
  if (!length(have)) return(NULL)
  out <- lapply(have, function(v) {
    u <- unique(s[[v]])
    if (length(u) > 1) {
      stop("bb_pair_summary.tsv has more than one value of ", v, " (",
           paste(u, collapse = ", "), "): the pairs were not all counted under ",
           "the same settings, so they must not be pooled", call. = FALSE)
    }
    u
  })
  names(out) <- have
  out
}

# summary_path defaults to bb_pair_summary.tsv beside the sites table; the run
# settings it records are attached to the result and checked by as_bb_input().
read_bb_sites <- function(path, summary_path = NULL) {
  d <- read.delim(path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  if (is.null(summary_path)) {
    summary_path <- file.path(dirname(path), "bb_pair_summary.tsv")
  }
  if (file.exists(summary_path)) {
    s <- read.delim(summary_path, sep = "\t", stringsAsFactors = FALSE)
    prov <- bb_provenance_from_summary(s)
    if (is.null(prov)) {
      warning("bb_pair_summary.tsv records no run settings, so cutoffs cannot ",
              "be checked against the pipeline's pre-filter: this results ",
              "directory predates them. Re-run the pipeline to record them.",
              call. = FALSE)
    }
    attr(d, "bb_provenance") <- prov
  }
  # called_in_* exist only in tables from the old LoFreq pipeline; new tables
  # get them from call_sites().
  for (v in intersect(c("called_in_donor", "called_in_recipient", "mask_pe_ppe",
                        "donor_prefilter", "recipient_prefilter"), names(d))) {
    d[[v]] <- as.logical(d[[v]])
  }
  d
}

# A cutoff below the pipeline's pre-filter is the quiet failure: the table never
# contained the sites that cutoff would call, so the estimate is built on a
# silently incomplete set rather than erroring. Refuse it when the table says
# what its pre-filter was.
check_prefilter <- function(sites, cutoff_af, allow_below = FALSE) {
  p <- bb_provenance(sites)
  # Nothing recorded: synthetic tables, simulations, or a results directory from
  # before this existed. The check cannot apply, and read_bb_sites() already
  # warns about the last of those, so stay quiet rather than warn on every call.
  if (is.null(p) || is.null(p$prefilter_min_af)) return(invisible(NULL))
  min_af <- suppressWarnings(as.numeric(p$prefilter_min_af))
  if (is.na(min_af) || cutoff_af >= min_af) return(invisible(NULL))
  msg <- sprintf(paste0("cutoff %g is below the pipeline's pre-filter of %g: sites ",
                        "between the two were never written to bb_sites.tsv, so the ",
                        "estimate would silently miss them. Raise the cutoff to %g or ",
                        "above, or re-run the pipeline with a lower prefilter_min_af."),
                 cutoff_af, min_af, min_af)
  if (allow_below) warning(msg, call. = FALSE) else stop(msg, call. = FALSE)
}

# Stops with a pointer to call_sites() when a table has not been called yet.
need_calls <- function(d) {
  if (!"called_in_donor" %in% names(d)) {
    stop("no called_in_donor column: run call_sites() (calibrate_floor.R) on the ",
         "sites first, or pass require_donor_call = FALSE", call. = FALSE)
  }
}

as_bb_input <- function(sites,
                        min_donor_af       = DONOR_AF_WINDOW[1],
                        max_donor_af       = DONOR_AF_WINDOW[2],
                        T                  = 0.01,
                        censor             = c("flat", "floor"),
                        min_depth          = 20,
                        exclude_pe_ppe     = TRUE,
                        require_donor_call = TRUE,
                        allow_below_prefilter = FALSE) {
  censor <- match.arg(censor)
  if (censor == "flat") check_prefilter(sites, T, allow_below_prefilter)
  if (censor == "floor") {
    if (!missing(T)) stop("censor = \"floor\" sets the threshold per site; drop T", call. = FALSE)
    if (is.null(sites$recipient_k_min)) {
      stop("censor = \"floor\" needs recipient_k_min: run call_sites(sites, ",
           "calibrate_floor(...)) first", call. = FALSE)
    }
  }
  d <- sites
  if (require_donor_call) { need_calls(d); d <- d[d$called_in_donor, ] }
  if (exclude_pe_ppe)     d <- d[!d$mask_pe_ppe, ]
  d <- d[d$donor_depth >= min_depth & d$recipient_depth >= min_depth, ]
  d <- d[d$donor_af >= min_donor_af & d$donor_af <= max_donor_af, ]

  k_R <- d$recipient_alt
  if (censor == "flat") {
    k_R[d$recipient_alt / d$recipient_depth < T] <- 0L       # below T: not detected
  } else {
    k_R[d$recipient_alt < d$recipient_k_min] <- 0L           # below the floor
  }

  out <- data.frame(
    pair = d$pair_id,
    pos  = d$pos,
    alt  = d$alt,
    nu_D = d$donor_af,          # from the mpileup read counts
    k_R  = as.integer(k_R),
    n_R  = as.integer(d$recipient_depth),
    stringsAsFactors = FALSE
  )
  if (censor == "floor") out$k_min_R <- as.integer(d$recipient_k_min)
  out
}

# Sites per pair surviving the filters: check this before fitting anything.
bb_site_counts <- function(dat) {
  as.data.frame(table(pair = dat$pair), responseName = "n_sites")
}
