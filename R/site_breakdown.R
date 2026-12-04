# ------------------------------------------------------------------------------
# site_breakdown.R
#
# Breaks down the intermediate-frequency sites that go into ViralBottleneck, to
# tell real within-host variants from artifacts:
#
#   recurrent positions  the same position polymorphic in many unrelated pairs.
#                        Real within-host variants should not recur across
#                        households, so these point to mapping/reference
#                        artifacts.
#   discordant pairs     pairs with many sites lost (recipient AF < lost_af) or
#                        fixed (recipient AF > fixed_af) in the recipient,
#                        suggesting a mixed infection or a different strain.
#   remainder            everything else: candidate genuine variants.
#
# Usage:
#   source("as_bb_input.R"); source("viralbottleneck.R"); source("site_breakdown.R")
#   sites <- read_bb_sites("../results/bb_sites.tsv")
#   bd    <- site_breakdown(sites)
#   print_site_breakdown(bd)
#   bd$recurrent_positions   # candidate blacklist
# ------------------------------------------------------------------------------

# `discordant_mad`: a pair is flagged when its lost + fixed count exceeds the
# median across pairs by more than this many MADs (and by at least 10 sites).
site_breakdown <- function(sites,
                           min_depth           = 20,
                           af_range            = DONOR_AF_WINDOW,
                           recurrent_min_pairs = 5,
                           lost_af             = 0.01,
                           fixed_af            = 0.95,
                           min_weaker_strand_frac = 0.10,
                           bin_size            = 1e4,
                           discordant_mad      = 5,
                           exclude_pe_ppe      = TRUE,
                           require_donor_call  = TRUE) {
  d <- vb_candidate_sites(sites, min_depth, exclude_pe_ppe, require_donor_call)
  d <- d[d$donor_af >= af_range[1] & d$donor_af <= af_range[2], ]
  if (!nrow(d)) stop("No intermediate-frequency sites left after filtering.")

  # positions: how many distinct pairs each is polymorphic in
  n_pairs_at_pos <- tapply(d$pair_id, d$pos, function(x) length(unique(x)))
  d$n_pairs_at_pos <- as.integer(n_pairs_at_pos[as.character(d$pos)])
  d$recurrent      <- d$n_pairs_at_pos >= recurrent_min_pairs
  d$fate <- ifelse(d$recipient_af < lost_af, "lost",
                   ifelse(d$recipient_af > fixed_af, "fixed", "kept"))
  # Strand bias from the re-counted reads, as in qc_sites(): the weaker strand
  # carries less than min_weaker_strand_frac of the donor's variant reads.
  tot <- d$donor_alt_fwd + d$donor_alt_rev
  d$strand_bias <- tot > 0 & pmin(d$donor_alt_fwd, d$donor_alt_rev) / tot < min_weaker_strand_frac

  pairs <- summarise_sites(d, "pair_id")
  pairs$n_pairs <- NULL
  discordant <- pairs$n_lost + pairs$n_fixed
  cutoff <- max(median(discordant) + discordant_mad * mad(discordant),
                median(discordant) + 10)
  pairs$discordant <- discordant > cutoff
  pairs <- pairs[order(-pairs$n_sites), ]
  discordant_pairs <- pairs$pair_id[pairs$discordant]

  # A site counts once, in the first group that applies, in this order.
  d$group <- factor(ifelse(d$recurrent, "recurrent",
                           ifelse(d$pair_id %in% discordant_pairs, "discordant pair", "remainder")),
                    levels = c("recurrent", "discordant pair", "remainder"))
  groups <- summarise_sites(d, "group")
  groups <- data.frame(groups[c("group", "n_sites")], frac_sites = groups$n_sites / nrow(d),
                       groups[c("n_pairs", "median_donor_af", "frac_strand_bias")])

  # recurrent positions and the genome bins they cluster in
  positions <- data.frame(pos = as.integer(names(n_pairs_at_pos)),
                          n_pairs = as.integer(n_pairs_at_pos))
  positions <- positions[positions$n_pairs >= recurrent_min_pairs, ]
  positions <- positions[order(-positions$n_pairs, positions$pos), ]
  bins <- as.data.frame(table(bin_start = floor(positions$pos / bin_size) * bin_size),
                        responseName = "n_recurrent_positions", stringsAsFactors = FALSE)
  bins$bin_start <- as.integer(bins$bin_start)
  bins <- bins[order(-bins$n_recurrent_positions), ]

  list(sites               = d,
       pairs               = pairs,
       groups              = groups,
       recurrent_positions = positions,
       recurrent_bins      = bins,
       discordant_pairs    = discordant_pairs,
       settings            = list(min_depth = min_depth, af_range = af_range,
                                  recurrent_min_pairs = recurrent_min_pairs,
                                  lost_af = lost_af, fixed_af = fixed_af,
                                  min_weaker_strand_frac = min_weaker_strand_frac,
                                  bin_size = bin_size,
                                  discordant_cutoff = cutoff))
}

# One summary row per level of column `by` (empty levels give NA summaries).
summarise_sites <- function(d, by) {
  rows <- lapply(split(d, d[[by]]), function(x) {
    data.frame(n_sites          = nrow(x),
               n_pairs          = length(unique(x$pair_id)),
               n_lost           = sum(x$fate == "lost"),
               n_fixed          = sum(x$fate == "fixed"),
               median_donor_af  = if (nrow(x)) median(x$donor_af) else NA_real_,
               frac_recurrent   = if (nrow(x)) mean(x$recurrent) else NA_real_,
               frac_strand_bias = if (nrow(x)) mean(x$strand_bias) else NA_real_)
  })
  data.frame(setNames(list(names(rows)), by), do.call(rbind, rows), row.names = NULL)
}

print_site_breakdown <- function(bd, n_bins = 8) {
  s <- bd$settings
  cat(sprintf("%d intermediate sites (donor AF %.2f-%.2f, depth >= %d) at %d positions in %d pairs\n\n",
              nrow(bd$sites), s$af_range[1], s$af_range[2], s$min_depth,
              length(unique(bd$sites$pos)), length(unique(bd$sites$pair_id))))
  cat("Groups (each site counted once: recurrent > discordant pair > remainder):\n")
  print(transform(bd$groups, frac_sites = round(frac_sites, 3),
                  median_donor_af = round(median_donor_af, 3),
                  frac_strand_bias = round(frac_strand_bias, 3)), row.names = FALSE)
  cat(sprintf("\n%d recurrent positions (in >= %d pairs). Top %d-kb bins:\n",
              nrow(bd$recurrent_positions), s$recurrent_min_pairs, s$bin_size / 1e3))
  print(head(bd$recurrent_bins, n_bins), row.names = FALSE)
  cat(sprintf("\nDiscordant pairs (lost + fixed > %.0f): %s\n\n", s$discordant_cutoff,
              if (length(bd$discordant_pairs)) paste(bd$discordant_pairs, collapse = ", ") else "none"))
  cat("Per pair:\n")
  p <- bd$pairs[, setdiff(names(bd$pairs), "discordant")]   # already listed above
  p[, c("median_donor_af", "frac_recurrent", "frac_strand_bias")] <-
    round(p[, c("median_donor_af", "frac_recurrent", "frac_strand_bias")], 2)
  print(p, row.names = FALSE)
  invisible(bd)
}
