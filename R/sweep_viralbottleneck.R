# ------------------------------------------------------------------------------
# sweep_viralbottleneck.R
#
# Re-runs ViralBottleneck over a grid of variant-calling thresholds and plots
# how the estimate and the site set change. If Nb moves a lot with the
# threshold, the estimate is driven by sequencing/mapping noise rather than by
# genuine within-host variants.
#
# Usage:
#   source("as_bb_input.R"); source("viralbottleneck.R")
#   source("sweep_viralbottleneck.R")
#   sites <- read_bb_sites("../results/bb_sites.tsv")
#   sw    <- sweep_viralbottleneck(sites, thresholds = c(0.01, 0.02, 0.05, 0.1))
#   plot_sweep(sw, sites, out_dir = "../results/sweep")
#
# Requires ggplot2 and patchwork.
# ------------------------------------------------------------------------------

library(ggplot2)
library(patchwork)

# Runs one ViralBottleneck call, keeping the "<n> sites were used" count the
# package prints. Returns NULL (with a warning) if the package errors, so one
# bad threshold does not kill the sweep.
#
# The package prints one such line per transmission pair, in the same order as
# the rows it returns, so the counts are assigned element-wise. Summing them
# and letting one value recycle across every row was the old behaviour, which
# reported the all-pairs total against each pair: that is why every per-pair
# row of results/sweep/vb_sweep.tsv carries the pooled figure of 7628.
#
# If the number of printed lines does not match the number of rows, the
# alignment is not trustworthy, so report NA rather than a plausible wrong
# number.
vb_run_quiet <- function(sites, variant_calling, pooled, ...) {
  out <- capture.output(
    res <- tryCatch(
      run_viralbottleneck(sites, variant_calling = variant_calling, pooled = pooled, ...),
      error = function(e) {
        warning(sprintf("variant_calling = %s, pooled = %s failed: %s",
                        variant_calling, pooled, conditionMessage(e)), call. = FALSE)
        NULL
      })
  )
  if (is.null(res)) return(res)
  n_used <- as.integer(regmatches(out, regexpr("[0-9]+(?= sites were used)",
                                               out, perl = TRUE)))
  if (length(n_used) == nrow(res)) {
    res$n_sites_used <- n_used
  } else {
    warning(sprintf(paste("variant_calling = %s, pooled = %s: %d site counts",
                          "printed for %d rows, reporting NA"),
                    variant_calling, pooled, length(n_used), nrow(res)),
            call. = FALSE)
    res$n_sites_used <- NA_integer_
  }
  res
}

# Sweeps `thresholds`; per_pair = TRUE also runs the per-pair estimates (about
# as slow again as the pooled runs). Extra arguments go to run_viralbottleneck().
sweep_viralbottleneck <- function(sites,
                                  thresholds = c(0.01, 0.02, 0.05, 0.1),
                                  per_pair   = TRUE,
                                  ...) {
  grid <- expand.grid(pooled = if (per_pair) c(TRUE, FALSE) else TRUE, vc = thresholds)
  runs <- Map(function(vc, pooled) {
    message(sprintf("variant_calling = %.3f, %s", vc, if (pooled) "pooled" else "per pair"))
    vb_run_quiet(sites, vc, pooled, ...)
  }, grid$vc, grid$pooled)
  res <- do.call(rbind, runs)
  rownames(res) <- NULL
  res
}

# Sites passing the package's donor filter at each threshold, approximated as
# depth >= min_depth in both hosts and donor minor-allele frequency >= threshold.
# Classified by donor AF to show what kind of site drives the estimate.
sweep_site_composition <- function(sites, thresholds, min_depth = 20,
                                   exclude_pe_ppe = TRUE, require_donor_call = TRUE) {
  d <- vb_candidate_sites(sites, min_depth, exclude_pe_ppe, require_donor_call)
  maf <- pmin(d$donor_af, 1 - d$donor_af)
  af_class <- cut(d$donor_af, c(-Inf, 0.05, 0.95, Inf),
                  labels = c("Donor frequency < 0.05", "Donor frequency 0.05-0.95",
                             "Donor frequency > 0.95"))
  do.call(rbind, lapply(thresholds, function(vc) {
    keep <- maf >= vc
    data.frame(variant_calling = vc,
               pair_id         = d$pair_id[keep],
               af_class        = af_class[keep],
               donor_af        = d$donor_af[keep],
               recipient_af    = d$recipient_af[keep])
  }))
}

# ---- plots ----

pal <- list(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a",
            grey = "#a3a29c", ink = "#0b0b0b", ink2 = "#52514e")

theme_sweep <- function() {
  theme_minimal(base_size = 11) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(colour = "#e6e5e0", linewidth = 0.3),
          axis.text          = element_text(colour = pal$ink2),
          plot.title         = element_text(colour = pal$ink, face = "bold"),
          plot.subtitle      = element_text(colour = pal$ink2),
          legend.position    = "top",
          legend.justification = "left",
          plot.background    = element_rect(fill = "#fcfcfb", colour = NA))
}

threshold_axis <- function(thresholds, expand = waiver()) {
  scale_x_log10(breaks = thresholds, labels = paste0(thresholds * 100, "%"), expand = expand)
}

# A. Pooled Nb (with CI) across thresholds, labelled with the sites used.
plot_pooled_nb <- function(sw) {
  p <- sw[sw$pair_id == "pooled", ]
  ggplot(p, aes(variant_calling, transmission_bottleneck_size)) +
    geom_errorbar(aes(ymin = CI_low, ymax = CI_high), width = 0.04,
                  colour = pal$blue, linewidth = 0.6) +
    geom_line(colour = pal$blue, linewidth = 0.7) +
    geom_point(colour = pal$blue, size = 2.5) +
    geom_text(aes(label = paste0("Size ", transmission_bottleneck_size,
                                 "\n", n_sites_used, " sites")),
              hjust = -0.15, vjust = -0.2, size = 3, colour = pal$ink2, lineheight = 0.9) +
    threshold_axis(unique(p$variant_calling), expand = expansion(mult = c(0.05, 0.15))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(title = "A. Pooled bottleneck estimate",
         subtitle = "Stable across thresholds = robust; drifting = noise-driven",
         x = "Variant-calling threshold", y = "Bottleneck size (95% confidence interval)") +
    theme_sweep()
}

# B. Per-pair Nb across thresholds (grey), with the pooled estimate (blue).
plot_per_pair_nb <- function(sw, Nbmax = 1000) {
  pp <- sw[sw$pair_id != "pooled", ]
  po <- sw[sw$pair_id == "pooled", ]
  if (!nrow(pp)) return(NULL)
  ggplot(pp, aes(variant_calling, transmission_bottleneck_size)) +
    geom_hline(yintercept = Nbmax, colour = pal$ink2, linewidth = 0.3, linetype = "dashed") +
    annotate("text", x = min(sw$variant_calling), y = Nbmax, label = sprintf("Upper limit of search grid (%d)", Nbmax),
             hjust = 0, vjust = -0.5, size = 3, colour = pal$ink2) +
    geom_line(aes(group = pair_id), colour = pal$grey, linewidth = 0.4, alpha = 0.7) +
    geom_point(colour = pal$grey, size = 1.2, alpha = 0.7) +
    geom_line(data = po, colour = pal$blue, linewidth = 1) +
    geom_point(data = po, colour = pal$blue, size = 2.5) +
    threshold_axis(unique(sw$variant_calling)) +
    scale_y_log10(expand = expansion(mult = c(0.05, 0.12))) +
    labs(title = "B. Per-pair estimates",
         subtitle = "Grey: one line per pair. Blue: pooled",
         x = "Variant-calling threshold", y = "Bottleneck size (log scale)") +
    theme_sweep()
}

# C. What the retained sites are: count by donor-AF class at each threshold.
plot_site_composition <- function(comp) {
  tab <- as.data.frame(table(variant_calling = comp$variant_calling,
                             af_class = comp$af_class))
  ggplot(tab, aes(variant_calling, Freq, fill = af_class)) +
    geom_col(width = 0.7, colour = "#fcfcfb", linewidth = 0.5) +
    scale_fill_manual(values = c(pal$aqua, pal$orange, pal$blue), name = NULL) +
    labs(title = "C. Sites passing the donor filter",
         subtitle = "Near-fixed sites (frequency > 0.95) are usually errors at lineage mutations",
         x = "Variant-calling threshold", y = "Sites (all pairs)") +
    theme_sweep()
}

# D. Donor vs recipient AF at the lowest threshold. Real transmitted minor
# variants sit off the corners; a heavy (1, 1) corner means fixed differences.
plot_af_scatter <- function(comp) {
  d <- comp[comp$variant_calling == min(comp$variant_calling), ]
  ggplot(d, aes(donor_af, recipient_af)) +
    geom_abline(colour = "#d5d4cf", linewidth = 0.4) +
    geom_point(colour = pal$blue, size = 0.8, alpha = 0.25, stroke = 0) +
    coord_equal() +
    labs(title = "D. Donor vs recipient allele frequency",
         subtitle = sprintf("Sites at the %s%% threshold, all pairs",
                            min(d$variant_calling) * 100),
         x = "Donor allele frequency", y = "Recipient allele frequency") +
    theme_sweep()
}

# Builds all panels, saves them to out_dir (if given) and returns the figure.
plot_sweep <- function(sw, sites, out_dir = NULL, min_depth = 20, Nbmax = 1000) {
  thresholds <- sort(unique(sw$variant_calling))
  comp <- sweep_site_composition(sites, thresholds, min_depth)
  panels <- Filter(Negate(is.null), list(plot_pooled_nb(sw), plot_per_pair_nb(sw, Nbmax),
                                         plot_site_composition(comp), plot_af_scatter(comp)))
  fig <- wrap_plots(panels, ncol = 2)
  if (!is.null(out_dir)) {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    ggsave(file.path(out_dir, "vb_sweep.pdf"), fig, width = 11, height = 9)
    ggsave(file.path(out_dir, "vb_sweep.png"), fig, width = 11, height = 9, dpi = 150)
    write.table(sw, file.path(out_dir, "vb_sweep.tsv"), sep = "\t",
                quote = FALSE, row.names = FALSE)
  }
  fig
}
