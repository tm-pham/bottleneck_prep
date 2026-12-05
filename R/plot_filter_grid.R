# ------------------------------------------------------------------------------
# plot_filter_grid.R
#
# Figures for the crossed filter grid written by run_filter_grid.R. Same
# palette and theme as plot_sweep(), so the panels sit beside the existing
# sweep figures without restyling.
#
# The grid has four filter axes and a linkage axis, which is more than one
# panel can carry. The marginal panels each hold the other three filters at
# the baseline (max_donor_af = 1, no strand filter, no recurrence masking,
# threshold 1%), which is the configuration that produced the reported
# Nb = 33, so each panel reads as "what moving this one filter does to the
# number as it stands".
#
# Every panel is drawn for all three linkage assumptions, never one alone.
# Site-wise treats each site as an independent draw, which Mtb's lack of
# recombination rules out; pair-level treats each pair as one draw, which
# throws away real within-host structure. The truth is bracketed, not picked.
#
#   source("plot_filter_grid.R"); plot_filter_grid(read_filter_grid(), "../results/filter_grid")
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ggplot2); library(patchwork)
})

# pal, theme_sweep from sweep_viralbottleneck.R
if (!exists("theme_sweep")) source("sweep_viralbottleneck.R")

lk_lab <- c(none = "Site-wise", cluster = "Clone-blocked", pair = "Pair-level")
lk_col <- c(none = pal$grey, cluster = pal$blue, pair = pal$orange)

BASELINE <- list(max_donor_af = 1, strand = 0, recur_k = NA, threshold = 0.01)

read_filter_grid <- function(path = "../results/filter_grid/grid.tsv") {
  d <- read.delim(path, stringsAsFactors = FALSE)
  d$blocks <- factor(d$blocks, levels = names(lk_lab))
  d
}

# Rows where every axis except `free` sits at the baseline.
at_baseline <- function(d, free) {
  keep <- rep(TRUE, nrow(d))
  for (nm in setdiff(names(BASELINE), free)) {
    v <- BASELINE[[nm]]
    keep <- keep & (if (is.na(v)) is.na(d[[nm]]) else !is.na(d[[nm]]) & d[[nm]] == v)
  }
  d[keep, ]
}

# The recurrence axis stores "off" as NA, which as.character() turns into a
# level factor() cannot hold, so the off setting silently vanished from the
# panel and from its ordering. Name it and put it first, where "no masking"
# belongs when the axis runs from loose to tight.
discrete_axis <- function(v) {
  if (anyNA(v)) {
    lv <- c("off", as.character(sort(unique(v[!is.na(v)]))))
    factor(ifelse(is.na(v), "off", as.character(v)), levels = lv)
  } else {
    factor(as.character(v), levels = as.character(sort(unique(v))))
  }
}

# One marginal panel: Nb against a single filter axis, three linkage lines.
# x is discrete because the four axes have incomparable units, and an unbounded
# fit is drawn hollow so a point that is not an estimate cannot be misread.
axis_panel <- function(d, free, title, xlab) {
  s <- at_baseline(d, free)
  if (!nrow(s)) return(NULL)
  s$x <- discrete_axis(s[[free]])
  s$solid <- ifelse(!s$nb_unbounded, "f", "h")
  ggplot(s, aes(x, nb, colour = blocks, group = blocks)) +
    geom_hline(yintercept = 33, linetype = "dashed", colour = pal$ink2, linewidth = 0.3) +
    geom_errorbar(aes(ymin = boot_lo, ymax = boot_hi), width = 0.12, linewidth = 0.5,
                  alpha = 0.7) +
    geom_line(linewidth = 0.7) +
    geom_point(aes(fill = solid), shape = 21, size = 2.6, stroke = 0.9) +
    scale_colour_manual(values = lk_col, labels = lk_lab, name = NULL) +
    # h must be genuinely hollow: "#fcfcfb" was indistinguishable from "white",
    # so the caption's bounded/censored distinction was invisible.
    scale_fill_manual(values = c(f = "white", h = NA), guide = "none") +
    scale_y_log10() +
    labs(title = title, x = xlab, y = "Nb (pair bootstrap)") +
    theme_sweep() + theme(legend.position = "none")
}

# Sites surviving each axis, on the same slices as the Nb panels. The question
# "does it collapse, or does the site set get too thin" needs this beside it.
sites_panel <- function(d) {
  axes <- list(list("max_donor_af", "Donor AF window"),
               list("strand",       "Weaker strand"),
               list("recur_k",      "Recurrence k"),
               list("threshold",    "Threshold"))

  # rbind() pools factor levels across the four facets, so a value shared by
  # two axes takes whichever position it first received. The strand axis has
  # 0.05 and so does the threshold axis, which pushed the threshold facet into
  # the order 0.05, 0.005, 0.01, 0.02. Prefixing each level with its axis keeps
  # the four orderings independent; the prefix is stripped off again at the
  # axis labels, so it never reaches the figure.
  lv <- character(0); parts <- list()
  for (j in seq_along(axes)) {
    a <- axes[[j]]
    s <- at_baseline(d, a[[1]])
    s <- s[s$blocks == "none", ]
    if (!nrow(s)) next
    f  <- discrete_axis(s[[a[[1]]]])
    lv <- c(lv, paste0(j, ":", levels(f)))
    parts[[length(parts) + 1L]] <-
      data.frame(axis = a[[2]], x = paste0(j, ":", as.character(f)),
                 n_sites = s$n_sites, stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, parts)
  out$axis <- factor(out$axis, levels = vapply(axes, `[[`, "", 2))
  out$x    <- factor(out$x, levels = lv)

  ggplot(out, aes(x, n_sites)) +
    geom_col(fill = pal$aqua, width = 0.65) +
    geom_text(aes(label = n_sites), vjust = -0.35, size = 2.6, colour = pal$ink2) +
    facet_wrap(~axis, scales = "free_x", nrow = 1) +
    scale_x_discrete(labels = function(z) sub("^[0-9]+:", "", z)) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.18))) +
    labs(title = "G. Sites surviving each filter",
         subtitle = paste("Other three axes held at the baseline, so the donor",
                          "window is open and the near-fixed sites are still in"),
         x = NULL, y = "Sites") +
    theme_sweep()
}

# Identifiability. A pair whose profile log-likelihood has not fallen by 1.92
# before the grid ends does not bound Nb from above, so its estimate is a
# censored observation. Counting these is the difference between a sweep that
# reports numbers and one that reports estimates.
unbounded_panel <- function(d) {
  s <- d[!is.na(d$n_pairs_unbounded), ]
  ggplot(s, aes(factor(blocks, levels = names(lk_lab)), n_pairs_unbounded,
                colour = blocks)) +
    geom_hline(yintercept = 24, linetype = "dotted", colour = pal$ink2, linewidth = 0.3) +
    geom_jitter(width = 0.22, height = 0.18, alpha = 0.45, size = 1.3) +
    stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.4,
                 colour = pal$ink) +
    scale_colour_manual(values = lk_col, guide = "none") +
    scale_x_discrete(labels = lk_lab) +
    labs(title = "E. Pairs that never bound Nb from above",
         subtitle = sprintf("One point per cell (%d cells); dotted line = all 24 pairs",
                            length(unique(d$cell))),
         x = NULL, y = "Pairs censored of 24") +
    theme_sweep()
}

# Where the whole grid lands, so the baseline can be seen in context rather
# than only against the one-filter-at-a-time slices.
spread_panel <- function(d) {
  bl <- at_baseline(d, character(0))
  ggplot(d, aes(nb, factor(blocks, levels = names(lk_lab)), colour = blocks)) +
    geom_jitter(width = 0, height = 0.22, alpha = 0.4, size = 1.3) +
    geom_point(data = bl, shape = 4, size = 3.4, stroke = 1.1, colour = pal$ink) +
    scale_colour_manual(values = lk_col, guide = "none") +
    scale_y_discrete(labels = lk_lab) +
    scale_x_log10() +
    labs(title = "D. Every cell in the grid",
         subtitle = "Cross marks the baseline that produced the reported 33",
         x = "Nb", y = NULL) +
    theme_sweep()
}

plot_filter_grid <- function(d, out_dir = NULL) {
  a <- axis_panel(d, "max_donor_af", "A. Donor frequency window",
                  "max_donor_af")
  b <- axis_panel(d, "strand", "B. Weaker-strand fraction",
                  "min weaker-strand fraction (donor)")
  cc <- axis_panel(d, "recur_k", "C. Recurrence masking",
                   "positions in >= k other pairs")
  # axis_panel() returns NULL for a panel with no data, and NULL + theme() is
  # an error, so the guard has to come before the addition rather than in the
  # Filter() below.
  leg <- axis_panel(d, "threshold", "F. Variant-calling threshold", "threshold")
  if (!is.null(leg))
    leg <- leg + theme(legend.position = "top", legend.justification = "left")
  panels <- Filter(Negate(is.null), list(a, b, cc, spread_panel(d),
                                         unbounded_panel(d), leg))
  fig <- wrap_plots(panels, ncol = 3) / sites_panel(d) +
    plot_layout(heights = c(2, 1)) +
    plot_annotation(
      title = "Filter sensitivity of the transmission bottleneck estimate",
      subtitle = paste("Dashed line is the reported Nb = 33. Hollow points are",
                       "fits where the pooled profile does not exclude Nb = 1000.",
                       "\nAll three linkage assumptions shown; the grey site-wise",
                       "line assumes free recombination, which Mtb does not have."),
      theme = theme_sweep())
  if (!is.null(out_dir)) {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    ggsave(file.path(out_dir, "filter_grid.pdf"), fig, width = 15, height = 11)
    ggsave(file.path(out_dir, "filter_grid.png"), fig, width = 15, height = 11, dpi = 150)
  }
  fig
}
