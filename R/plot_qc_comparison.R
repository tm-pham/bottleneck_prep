# ------------------------------------------------------------------------------
# plot_qc_comparison.R
#
# Figures for the QC configurations built in qc_filters.R: what the candidate
# exclusions do to the estimate, and why they are warranted.
#
# Two figures:
#   qc_comparison   A-D  what changes under each configuration
#   qc_mechanism    A-C  the evidence behind the two exclusions
#
# Palette and theme are reused from sweep_viralbottleneck.R so these sit beside
# the existing sweep figure. The three categorical hues were checked for
# colour-vision separation; aqua falls below 3:1 against the surface, so every
# panel that uses it also carries direct labels or a legend, and the numbers are
# written to TSV beside the figure.
#
# Usage:
#   source("as_bb_input.R"); source("viralbottleneck.R"); source("site_breakdown.R")
#   source("qc_filters.R"); source("sweep_viralbottleneck.R")
#   source("plot_qc_comparison.R")
#   source(".../code/simulation/R/estimate.R")
#   sites <- read_bb_sites("../results/bb_sites.tsv")
#   hot   <- recurrent_regions(sites, min_pairs = 5, merge_gap = 500)
#   cfg   <- qc_config_default(hot, exclude_pairs = "COL_006")
#   plot_qc(sites, cfg, hot, exclude_pairs = "COL_006", out_dir = "../results/qc")
# ------------------------------------------------------------------------------

# Candidate sites labelled by what each exclusion would do to them. One class
# per site, in precedence order, so the classes partition the site set.
qc_site_classes <- function(sites, mask_bed, exclude_pairs = NULL,
                            af_range = c(0.05, 0.95), min_depth = 20) {
  d <- vb_candidate_sites(sites, min_depth, exclude_pe_ppe = TRUE, require_donor_call = TRUE)
  d <- d[d$donor_af >= af_range[1] & d$donor_af <= af_range[2], ]
  bed <- if (is.character(mask_bed)) read_mask_bed(mask_bed) else mask_bed
  d$masked   <- in_mask(d$chrom, d$pos, bed)
  d$excluded <- !is.null(exclude_pairs) & d$pair_id %in% exclude_pairs
  d$class <- factor(ifelse(d$excluded, "Mixed-infection pair",
                    ifelse(d$masked, "Inside mask", "Retained")),
                    levels = c("Retained", "Inside mask", "Mixed-infection pair"))
  d
}

# Grid-ceiling reference: a solid hairline with a direct label, not a dashed
# rule, so it does not read as part of the grid.
ceiling_rule <- function(x_at, Nbmax) {
  list(geom_hline(yintercept = Nbmax, colour = pal$grey, linewidth = 0.3),
       annotate("text", x = x_at, y = Nbmax, label = sprintf("Search grid ceiling (%d)", Nbmax),
                hjust = 0, vjust = -0.6, size = 2.9, colour = pal$ink2))
}

# A. Pooled estimate per configuration, with its interval and the sites behind it.
plot_qc_pooled <- function(cmp) {
  cmp$config <- factor(cmp$config, levels = cmp$config)
  ggplot(cmp, aes(config, nb)) +
    geom_errorbar(aes(ymin = ifelse(is.na(boot_lo), nb_lo, boot_lo),
                      ymax = ifelse(is.na(boot_hi), nb_hi, boot_hi)),
                  width = 0.12, colour = pal$blue, linewidth = 0.6) +
    geom_point(colour = pal$blue, size = 2.8) +
    geom_text(aes(label = sprintf("%g\n%d sites", nb, n_sites)),
              nudge_x = 0.18, hjust = 0, size = 2.9, colour = pal$ink2, lineheight = 0.95) +
    scale_x_discrete() +
    scale_y_continuous(expand = expansion(mult = c(0.12, 0.18))) +
    labs(title = "A. Pooled bottleneck estimate",
         subtitle = "Bars are the pair-level bootstrap interval, which resamples pairs rather than sites",
         x = NULL, y = "Bottleneck size") +
    theme_sweep()
}

# B. Per-pair estimates. Emphasis form: every pair recedes to grey, the pooled
# estimate carries the accent, because the point is the spread around it.
plot_qc_per_pair <- function(pp, cmp, Nbmax = 1000) {
  lv <- cmp$config
  pp$config <- factor(pp$config, levels = lv)
  po <- data.frame(config = factor(cmp$config, levels = lv), nb = cmp$nb)
  ggplot(pp, aes(config, nb)) +
    ceiling_rule(0.6, Nbmax) +
    geom_line(aes(group = pair_id), colour = pal$grey, linewidth = 0.35, alpha = 0.6) +
    geom_point(colour = pal$grey, size = 1.1, alpha = 0.6) +
    geom_line(data = po, aes(group = 1), colour = pal$blue, linewidth = 1) +
    geom_point(data = po, colour = pal$blue, size = 2.6) +
    geom_text(data = po[1, ], aes(label = "Pooled"), nudge_y = -0.12, vjust = 1,
              size = 3, colour = pal$blue, fontface = "bold") +
    scale_x_discrete() +
    scale_y_log10(expand = expansion(mult = c(0.06, 0.14))) +
    labs(title = "B. Per-pair estimates",
         subtitle = "One grey line per pair. This spread is what the pooled estimate in A averages over",
         x = NULL, y = "Bottleneck size (log scale)") +
    theme_sweep()
}

# C. What each configuration keeps and drops, by reason. Part-to-whole, so a
# stacked bar, with a surface gap between segments rather than a border.
# Reasons come from each configuration's own arguments, not from its label.
plot_qc_composition <- function(d, cmp, configs) {
  tab <- do.call(rbind, lapply(cmp$config, function(cn) {
    a <- configs[[cn]]
    masks <- !is.null(a$mask_bed) || isTRUE(a$drop_recurrent)
    drops <- length(a$exclude_pairs) > 0
    # pairs are dropped first, so a masked site in a dropped pair counts once,
    # under the pair. Matches the order qc_sites() applies.
    n_excl <- if (drops) sum(d$excluded) else 0L
    n_mask <- if (masks) sum(d$masked & !(drops & d$excluded)) else 0L
    data.frame(config = cn,
               class = levels(d$class),
               n = c(nrow(d) - n_excl - n_mask, n_mask, n_excl),
               stringsAsFactors = FALSE)
  }))
  tab$config <- factor(tab$config, levels = cmp$config)
  tab$class  <- factor(tab$class, levels = levels(d$class))
  ggplot(tab, aes(config, n, fill = class)) +
    geom_col(width = 0.66, colour = "#fcfcfb", linewidth = 0.8,
             position = position_stack(reverse = TRUE)) +
    scale_fill_manual(values = c(Retained = pal$blue, `Inside mask` = pal$orange,
                                 `Mixed-infection pair` = pal$aqua), name = NULL) +
    scale_x_discrete() +
    labs(title = "C. Sites kept and removed, by reason",
         subtitle = "Same candidate set throughout: donor frequency 0.05-0.95, depth >= 20",
         x = NULL, y = "Sites (all pairs)") +
    theme_sweep()
}

# D. Why masking changes the estimate. Small multiples rather than three
# overlapping clouds; the facet strip carries identity, so one hue throughout.
plot_qc_af <- function(d) {
  ggplot(d, aes(donor_af, recipient_af)) +
    geom_abline(colour = "#d5d4cf", linewidth = 0.4) +
    geom_point(colour = pal$blue, size = 0.7, alpha = 0.22, stroke = 0) +
    facet_wrap(~ class, nrow = 1) +
    scale_x_continuous(breaks = c(0, 0.5, 1), limits = c(0, 1)) +
    scale_y_continuous(breaks = c(0, 0.5, 1), limits = c(0, 1)) +
    labs(title = "D. Donor against recipient allele frequency",
         subtitle = "Masked sites hug the diagonal: an artifact recurs at the same frequency in both hosts",
         caption = NULL,
         x = "Donor allele frequency", y = "Recipient allele frequency") +
    theme_sweep() +
    theme(panel.grid.major.x = element_line(colour = "#e6e5e0", linewidth = 0.3),
          strip.text = element_text(colour = pal$ink, face = "bold", size = 9))
}

# ---- mechanism figure -------------------------------------------------------

# A. Recurrent positions along the genome, with the biggest windows labelled.
plot_recurrent_map <- function(sites, hot, min_pairs = 5,
                               af_range = c(0.05, 0.95), min_depth = 20) {
  d <- vb_candidate_sites(sites, min_depth, TRUE, TRUE)
  d <- d[d$donor_af >= af_range[1] & d$donor_af <= af_range[2], ]
  np <- tapply(d$pair_id, d$pos, function(x) length(unique(x)))
  pos <- data.frame(pos = as.integer(names(np)), n_pairs = as.integer(np))
  # label the biggest windows, but never two that would print on top of each
  # other: take them in size order and skip any within min_sep of one already kept
  cand <- hot[order(-hot$n_positions), ]
  cand$mb <- (cand$start + cand$end) / 2e6
  min_sep <- 0.25
  keep <- logical(nrow(cand))
  for (i in seq_len(nrow(cand))) {
    if (!any(keep) || all(abs(cand$mb[i] - cand$mb[keep]) >= min_sep)) keep[i] <- TRUE
    if (sum(keep) == 3) break
  }
  lab <- cand[keep, ]
  ggplot(pos, aes(pos / 1e6, n_pairs)) +
    geom_hline(yintercept = min_pairs, colour = pal$grey, linewidth = 0.3) +
    annotate("text", x = 0, y = min_pairs, hjust = 0, vjust = -0.6, size = 2.9,
             colour = pal$ink2, label = sprintf("Recurrence threshold (%d pairs)", min_pairs)) +
    geom_point(colour = pal$blue, size = 0.9, alpha = 0.5, stroke = 0) +
    geom_text(data = lab, aes(mb, max_pairs, label = sprintf("%.2f Mb\n%d positions", mb, n_positions)),
              size = 2.8, colour = pal$orange, vjust = -0.3, lineheight = 0.95, fontface = "bold") +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.22))) +
    labs(title = "A. Where recurrent positions sit",
         subtitle = "Recurrence concentrates in a few windows, as mapping artifacts do",
         x = "Genome position (Mb)", y = "Pairs polymorphic at this position") +
    theme_sweep()
}

# B. Frequency coherence per pair: the test that separates a real second strain
# from independent artifacts. A co-infecting strain puts its sites at one
# frequency, so it lands bottom-centre; artifacts scatter, so they land high.
plot_af_coherence <- function(sites, hot, exclude_pairs = NULL,
                              af_range = c(0.05, 0.95), min_depth = 20) {
  d <- qc_site_classes(sites, hot, exclude_pairs = NULL, af_range, min_depth)
  d$grp <- ifelse(d$masked, "Inside mask", "Outside mask")
  rows <- do.call(rbind, lapply(split(d, list(d$pair_id, d$grp), drop = TRUE), function(x) {
    if (nrow(x) < 5) return(NULL)
    data.frame(pair_id = x$pair_id[1], grp = x$grp[1], n = nrow(x),
               med_af = median(x$donor_af),
               cv_af = sd(x$donor_af) / mean(x$donor_af),
               stringsAsFactors = FALSE)
  }))
  lab <- rows[rows$pair_id %in% exclude_pairs & rows$grp == "Outside mask", ]
  ggplot(rows, aes(med_af, cv_af, colour = grp, size = n)) +
    geom_point(alpha = 0.75, stroke = 0) +
    geom_text(data = lab, aes(label = pair_id), colour = pal$ink, size = 3,
              vjust = -1.3, fontface = "bold", show.legend = FALSE) +
    scale_colour_manual(values = c(`Inside mask` = pal$orange, `Outside mask` = pal$blue),
                        name = NULL) +
    scale_size_area(max_size = 5, name = "Sites") +
    labs(title = "B. Frequency coherence, per pair",
         subtitle = "A real co-infecting strain sits low and right",
         x = "Median donor allele frequency", y = "Coefficient of variation") +
    theme_sweep() +
    theme(legend.box = "horizontal")
}

# C. The excluded pair's own frequency spectrum. Two complementary modes are
# two strains; the sum of the modes is one genome.
plot_mixture_spectrum <- function(sites, pair, hot, af_range = c(0.05, 0.95),
                                  min_depth = 20) {
  d <- qc_site_classes(sites, hot, exclude_pairs = NULL, af_range, min_depth)
  x <- d[d$pair_id == pair & !d$masked, ]
  if (!nrow(x)) return(NULL)
  ggplot(x, aes(donor_af)) +
    geom_histogram(binwidth = 0.025, fill = pal$blue, colour = "#fcfcfb", linewidth = 0.3) +
    coord_cartesian(xlim = c(0, 1)) +   # clip the view, never drop bins
    labs(title = sprintf("C. Donor frequency spectrum, %s", pair),
         subtitle = "Two modes summing to one genome: two strains, not within-host diversity",
         x = "Donor allele frequency", y = "Sites outside the mask") +
    theme_sweep()
}

# ---- assembly ---------------------------------------------------------------

# Builds both figures, writes them and the numbers behind them to out_dir.
plot_qc <- function(sites, configs, mask_bed, exclude_pairs = NULL,
                    out_dir = NULL, estimator = nb_fit_bb, Nbmax = 1000,
                    boot = TRUE, B = 2000, ...) {
  cmp <- compare_qc(sites, configs, estimator = estimator, boot = boot, B = B, ...)
  pp  <- compare_qc_per_pair(sites, configs, estimator = estimator, boot = FALSE, ...)
  d   <- qc_site_classes(sites, mask_bed, exclude_pairs)

  fig1 <- ((plot_qc_pooled(cmp) + plot_qc_per_pair(pp, cmp, Nbmax)) /
           (plot_qc_composition(d, cmp, configs) + plot_qc_af(d) +
              plot_layout(widths = c(1, 1.5)))) +
    plot_annotation(caption = paste(qc_config_legend(), collapse = "\n"),
                    theme = theme(plot.caption = element_text(hjust = 0, size = 8.5,
                                                              colour = pal$ink2,
                                                              lineheight = 1.25),
                                  plot.background = element_rect(fill = "#fcfcfb", colour = NA)))
  panels2 <- Filter(Negate(is.null), list(
    plot_recurrent_map(sites, mask_bed),
    plot_af_coherence(sites, mask_bed, exclude_pairs),
    if (length(exclude_pairs)) plot_mixture_spectrum(sites, exclude_pairs[1], mask_bed)))
  # A spans the top, B and C share the row below, so no quadrant is left empty
  fig2 <- if (length(panels2) == 3) {
    panels2[[1]] / (panels2[[2]] + panels2[[3]])
  } else wrap_plots(panels2, ncol = 2)

  if (!is.null(out_dir)) {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    ggsave(file.path(out_dir, "qc_comparison.pdf"), fig1, width = 13, height = 10)
    ggsave(file.path(out_dir, "qc_comparison.png"), fig1, width = 13, height = 10, dpi = 150)
    ggsave(file.path(out_dir, "qc_mechanism.pdf"), fig2, width = 13, height = 9)
    ggsave(file.path(out_dir, "qc_mechanism.png"), fig2, width = 13, height = 9, dpi = 150)
    write.table(flatten_config(cmp), file.path(out_dir, "qc_comparison.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(flatten_config(pp), file.path(out_dir, "qc_comparison_per_pair.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    message("wrote figures and tables to ", out_dir)
  }
  invisible(list(comparison = fig1, mechanism = fig2, cmp = cmp, per_pair = pp, sites = d))
}


# ---- threshold sweeps -------------------------------------------------------

# A. The count-based rule across its own threshold. If Nb drifts with k, the
# rule is not identifying a fixed set of bad positions.
plot_recurrence_sweep <- function(sw) {
  sw$k <- as.integer(sw$config)
  ggplot(sw, aes(k, nb)) +
    geom_line(colour = pal$blue, linewidth = 0.7) +
    geom_errorbar(aes(ymin = nb_lo, ymax = nb_hi), width = 0.35,
                  colour = pal$blue, linewidth = 0.6) +
    geom_point(colour = pal$blue, size = 2.4) +
    geom_text(aes(label = sprintf("%d sites", n_sites)), nudge_y = 0.55,
              size = 2.8, colour = pal$ink2) +
    scale_x_continuous(breaks = sw$k) +
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.2))) +
    labs(title = "A. Recurrence threshold",
         subtitle = "Drop positions polymorphic in at least k pairs, mixed pair also dropped. Bars are the profile-likelihood interval: most collapse to one grid point",
         x = "k (pairs a position must appear in to be dropped)",
         y = "Bottleneck size") +
    theme_sweep()
}

# B. Both configurations across the variant-calling threshold. Two series, so a
# legend, and the endpoints are direct-labelled.
plot_threshold_sweep <- function(th) {
  th$label <- gsub("\n", " ", th$config)
  th$label <- factor(th$label, levels = unique(th$label))
  ends <- th[th$threshold == max(th$threshold), ]
  ggplot(th, aes(threshold, nb, colour = label, group = label)) +
    geom_line(linewidth = 0.7) +
    geom_errorbar(aes(ymin = nb_lo, ymax = nb_hi), width = 0.04, linewidth = 0.6) +
    geom_point(size = 2.4) +
    geom_text(data = ends, aes(label = sprintf("%g", nb)), nudge_x = 0.06,
              size = 3, show.legend = FALSE) +
    scale_colour_manual(values = c(pal$grey, pal$blue), name = NULL) +
    scale_x_log10(breaks = unique(th$threshold),
                  labels = paste0(unique(th$threshold) * 100, "%"),
                  expand = expansion(mult = c(0.08, 0.18))) +
    labs(title = "B. Variant-calling threshold",
         subtitle = "Neither line is flat: the estimate tracks the cutoff it was given",
         x = "Variant-calling threshold", y = "Bottleneck size") +
    theme_sweep()
}

# C. Sites surviving each configuration across the calling threshold, so the
# estimate in B can be read against how much data is left to support it.
plot_threshold_sites <- function(th) {
  th$label <- gsub("\n", " ", th$config)
  th$label <- factor(th$label, levels = unique(th$label))
  ggplot(th, aes(threshold, n_sites, colour = label, group = label)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 2.4) +
    scale_colour_manual(values = c(pal$grey, pal$blue), name = NULL) +
    scale_x_log10(breaks = unique(th$threshold),
                  labels = paste0(unique(th$threshold) * 100, "%")) +
    scale_y_log10() +
    labs(title = "C. Sites behind each estimate",
         subtitle = "Read panel B against this: a stable estimate on 50 sites is not reassurance",
         x = "Variant-calling threshold", y = "Sites (log scale)") +
    theme_sweep()
}

# Builds the sweep figure. `configs` should be the two worth contrasting:
# no exclusions, and the configuration you intend to report.
plot_qc_sweeps <- function(sites, mask_bed, exclude_pairs = NULL,
                           ks = c(2, 3, 5, 7, 10, 13),
                           thresholds = c(0.01, 0.02, 0.05, 0.10),
                           out_dir = NULL, estimator = nb_fit_bb, ...) {
  sw <- compare_qc(sites, qc_config_recurrent_sweep(ks, exclude_pairs),
                   estimator = estimator, ...)
  two <- qc_config_default(mask_bed, exclude_pairs)[c("No exclusions",
                                                      "Region mask\n+ drop pair")]
  th <- compare_qc_threshold(sites, two, thresholds, estimator = estimator, ...)

  fig <- plot_recurrence_sweep(sw) / (plot_threshold_sweep(th) + plot_threshold_sites(th))
  if (!is.null(out_dir)) {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    ggsave(file.path(out_dir, "qc_sweeps.pdf"), fig, width = 13, height = 9)
    ggsave(file.path(out_dir, "qc_sweeps.png"), fig, width = 13, height = 9, dpi = 150)
    write.table(flatten_config(sw), file.path(out_dir, "qc_sweep_recurrence.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(flatten_config(th), file.path(out_dir, "qc_sweep_threshold.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    message("wrote sweep figure and tables to ", out_dir)
  }
  invisible(list(figure = fig, recurrence = sw, threshold = th))
}


# ---- linkage ----------------------------------------------------------------

# Every configuration re-fitted under the three linkage assumptions, which is
# the sensitivity analysis that matters most for a clonal organism.
compare_qc_linkage <- function(sites, configs,
                               linkage = c("none", "cluster", "pair"),
                               estimator = nb_fit_bb, B = 2000, gap = 0.05, ...) {
  grid <- expand.grid(config = names(configs), linkage = linkage,
                      stringsAsFactors = FALSE)
  rows <- Map(function(nm, lk) {
    a <- configs[[nm]]; a$verbose <- FALSE
    s <- do.call(qc_sites, c(list(sites), a))
    message(sprintf("compare_qc_linkage: %s / %s", gsub("\n", " ", nm), lk))
    r <- estimator(s, blocks = lk, boot = TRUE, B = B, gap = gap, ...)
    data.frame(config = nm, linkage = lk,
               r[setdiff(names(r), "nb_pair")], stringsAsFactors = FALSE)
  }, grid$config, grid$linkage)
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out$linkage <- factor(out$linkage, levels = linkage)
  out
}

lk_labels <- c(none = "Site-wise (free recombination)",
               cluster = "Frequency-clustered blocks",
               pair = "One block per pair (maximal linkage)")

# A. The estimate under each linkage assumption, with the pair bootstrap.
plot_linkage_nb <- function(lk, cmp_order) {
  lk$config <- factor(lk$config, levels = cmp_order)
  lk$lab <- factor(lk_labels[as.character(lk$linkage)], levels = lk_labels)
  pos <- position_dodge(width = 0.6)
  ggplot(lk, aes(config, nb, colour = lab, group = lab)) +
    geom_errorbar(aes(ymin = boot_lo, ymax = boot_hi), width = 0.25,
                  linewidth = 0.6, position = pos) +
    geom_point(size = 2.6, position = pos) +
    scale_colour_manual(values = c(pal$grey, pal$blue, pal$orange), name = NULL) +
    scale_y_log10() +
    guides(colour = guide_legend(nrow = 1)) +
    labs(title = "A. Linkage assumption moves the estimate further than any filter does",
         subtitle = "Bars are the pair-level bootstrap. Mtb does not recombine, so the site-wise fit is the wrong end",
         x = NULL, y = "Bottleneck size (log scale)") +
    theme_sweep()
}

# B. How far the effective sample size collapses under each assumption.
plot_linkage_units <- function(lk, cmp_order) {
  lk$config <- factor(lk$config, levels = cmp_order)
  lk$lab <- factor(lk_labels[as.character(lk$linkage)], levels = lk_labels)
  ggplot(lk, aes(config, n_blocks, colour = lab, group = lab)) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 2.6) +
    scale_colour_manual(values = c(pal$grey, pal$blue, pal$orange), name = NULL) +
    scale_y_log10() +
    guides(colour = guide_legend(nrow = 1)) +
    labs(title = "B. Independent observations the likelihood is given",
         subtitle = "The site-wise fit credits thousands of draws where the clonal truth supplies tens",
         x = NULL, y = "Blocks (log scale)") +
    theme_sweep()
}

plot_qc_linkage <- function(sites, configs, out_dir = NULL, B = 2000,
                            estimator = nb_fit_bb, ...) {
  lk <- compare_qc_linkage(sites, configs, estimator = estimator, B = B, ...)
  ord <- names(configs)
  fig <- (plot_linkage_nb(lk, ord) / plot_linkage_units(lk, ord)) +
    plot_layout(guides = "collect") &
    theme(legend.position = "top", legend.justification = "left")
  if (!is.null(out_dir)) {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    ggsave(file.path(out_dir, "qc_linkage.pdf"), fig, width = 13, height = 9)
    ggsave(file.path(out_dir, "qc_linkage.png"), fig, width = 13, height = 9, dpi = 150)
    write.table(flatten_config(lk), file.path(out_dir, "qc_linkage.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    message("wrote linkage figure and table to ", out_dir)
  }
  invisible(list(figure = fig, linkage = lk))
}
