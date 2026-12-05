# ------------------------------------------------------------------------------
# test_qc_filters.R
#
# Checks for qc_filters.R and plot_qc_comparison.R. Base R, no test framework:
# every check prints PASS or FAIL. Run after changing either file.
#
#   cd R && Rscript test_qc_filters.R
#
# The checks that matter most, and why they are here:
#
#   in_mask vs the pipeline  an R-side mask must select exactly the rows the
#                            Nextflow mask selects, or numbers shift when the
#                            BED is promoted to assets/.
#   TSV round-trip           config names carry a line break for figure axes; one
#                            reaching a TSV splits the row. This bug shipped once.
#   singleton blocks         block_loglik with one site per block must reduce
#                            exactly to the site-wise likelihood.
#   polarisation invariance  relabelling which allele is alt must not move Nb.
#   no spurious Nb = 1       a pair with a flat likelihood must report NA, not
#                            the first point of the grid.
# ------------------------------------------------------------------------------

setwd("/Users/tm-pham/academia/bottleneck_prep/R")
estimate_r <- "/Users/tm-pham/academia/UoU/EvoEpidemiology/TB_transmission_bottleneck/code/simulation/R/estimate.R"
source("as_bb_input.R"); source("viralbottleneck.R"); source("site_breakdown.R")
source("qc_filters.R"); source("sweep_viralbottleneck.R"); source(estimate_r)

pass <- 0L; fail <- 0L
ok <- function(label, cond) {
  good <- isTRUE(cond)
  if (good) pass <<- pass + 1L else fail <<- fail + 1L
  cat(sprintf("%-58s %s\n", label, if (good) "PASS" else "** FAIL **"))
}

# --- merge_regions unit tests ---
m <- merge_regions(data.frame(chrom="c", start=c(10,20,5), end=c(15,25,12)))
ok("overlapping merge (5,12]+(10,15] -> (5,15]", nrow(m)==2 && m$start[1]==5 && m$end[1]==15)
m <- merge_regions(data.frame(chrom="c", start=c(1,5), end=c(5,9)))
ok("abutting (1,5]+(5,9] merge to (1,9]", nrow(m)==1 && m$start==1 && m$end==9)
m <- merge_regions(data.frame(chrom="c", start=c(1,6), end=c(5,9)))
ok("disjoint (1,5]+(6,9] stay separate", nrow(m)==2)
m <- merge_regions(data.frame(chrom=c("a","b"), start=c(1,1), end=c(5,5)))
ok("two chromosomes kept apart", nrow(m)==2 && all(sort(m$chrom)==c("a","b")))
m <- merge_regions(data.frame(chrom="c", start=c(1,2), end=c(100,3)))
ok("nested region absorbed", nrow(m)==1 && m$end==100)
ok("empty BED -> empty result", nrow(merge_regions(data.frame(chrom=character(0),start=integer(0),end=integer(0))))==0)

# --- in_mask vs the pipeline's own naive test, on the real PE/PPE BED ---
bed <- read_mask_bed("../assets/H37Rv_ppe.bed.gz")
sites <- read_bb_sites("../results/bb_sites.tsv")
# naive test, exactly as build_bb_table.R does it
pos_i <- as.integer(sites$pos)
naive <- vapply(seq_len(nrow(sites)), function(i)
  any(bed$chrom == sites$chrom[i] & bed$start < pos_i[i] & pos_i[i] <= bed$end), logical(1))
fast <- in_mask(sites$chrom, sites$pos, bed)
ok(sprintf("in_mask == pipeline mask on %d rows", nrow(sites)), identical(naive, fast))
ok("in_mask reproduces stored mask_pe_ppe column", identical(fast, sites$mask_pe_ppe))
ok("boundary: pos == end is inside", in_mask("c", 5, data.frame(chrom="c",start=1,end=5)))
ok("boundary: pos == start is outside", !in_mask("c", 1, data.frame(chrom="c",start=1,end=5)))
ok("NULL bed masks nothing", !any(in_mask(sites$chrom[1:10], sites$pos[1:10], NULL)))

# --- single-position round trip: position p as (p-1, p] ---
p <- 1977L
ok("single position round-trips", in_mask("NC_000962.3", p, data.frame(chrom="NC_000962.3", start=p-1L, end=p)) &&
                                   !in_mask("NC_000962.3", p+1L, data.frame(chrom="NC_000962.3", start=p-1L, end=p)))

# --- qc_sites switches ---
s0 <- qc_sites(sites, mask_bed = NULL, declust_bp = 0, verbose = FALSE)
ok("all switches off is a no-op", identical(nrow(s0), nrow(sites)))
s1 <- qc_sites(sites, mask_bed = NULL, declust_bp = 0, exclude_pairs = "COL_006", verbose = FALSE)
ok("exclude_pairs drops exactly that pair", !("COL_006" %in% s1$pair_id) &&
     nrow(s1) == sum(sites$pair_id != "COL_006"))
# The numbers pinned below (151 positions, 397 sites, Nb 18/19/22, the
# unbounded-pair counts) were all computed under the donor window that was in
# force before 2026-12-04, when DONOR_AF_WINDOW narrowed to 0.1-0.89 after
# Garcia-Marin 2026. They are regression tests for the machinery, not for the
# current default, so they state that window explicitly.
OLD_W <- c(0.05, 0.95)

# Adds that window to every configuration of a comparison set, so the harness
# filters over the same band the pinned numbers were computed on.
with_old_w <- function(cfg) lapply(cfg, function(a) { a$af_range <- OLD_W; a })
OLD_FIT <- list(min_donor_af = OLD_W[1], max_donor_af = OLD_W[2])

hot0 <- recurrent_regions(sites, min_pairs = 5, af_range = OLD_W)
ok("recurrent_regions covers all 151 positions, no collateral",
   sum(hot0$n_positions) == 151 && sum(hot0$end - hot0$start) == 151)
s2 <- qc_sites(sites, mask_bed = hot0, af_range = OLD_W, verbose = FALSE)
ok("mask removes the recurrent positions", !any(s2$pos %in% hot0$end))

# --- donor strand filter ---
# Synthetic rows with known strand splits, so the arithmetic is checked exactly
# rather than inferred from the real table. Fractions are 0, 0.1, 0.2, 0.5 and
# then a row with no donor variant reads at all.
syn <- data.frame(chrom = "c", pos = 1:5, pair_id = "P",
                  donor_alt_fwd = c(10, 9, 8, 5, 0),
                  donor_alt_rev = c( 0, 1, 2, 5, 0),
                  stringsAsFactors = FALSE)
ok("strand filter off by default is a no-op",
   identical(nrow(qc_sites(syn, declust_bp = 0, verbose = FALSE)), 5L))
ok("explicit zero thresholds are a no-op",
   nrow(qc_sites(syn, declust_bp = 0, min_weaker_strand_frac = 0, min_strand_reads = 0,
                 verbose = FALSE)) == 5)
r <- qc_sites(syn, declust_bp = 0, min_weaker_strand_frac = 0.10, verbose = FALSE)
ok("weaker-strand fraction 0.10 drops only the one-strand row",
   nrow(r) == 4 && !(1 %in% r$pos))
r <- qc_sites(syn, declust_bp = 0, min_weaker_strand_frac = 0.20, verbose = FALSE)
ok("fraction 0.20 drops the 0 and 0.1 rows", nrow(r) == 3 && !any(c(1, 2) %in% r$pos))
r <- qc_sites(syn, declust_bp = 0, min_strand_reads = 2, verbose = FALSE)
ok("min_strand_reads = 2 keeps rows with >= 2 reads each way",
   nrow(r) == 3 && identical(sort(r$pos), c(3L, 4L, 5L)))
ok("a row with no donor variant reads is never dropped on strand grounds",
   5 %in% qc_sites(syn, declust_bp = 0, min_weaker_strand_frac = 0.5, verbose = FALSE)$pos)
ok("a fraction above 0.5 is refused rather than dropping everything",
   inherits(try(qc_sites(syn, declust_bp = 0, min_weaker_strand_frac = 0.6, verbose = FALSE),
                silent = TRUE), "try-error"))
ok("a negative read threshold is refused",
   inherits(try(qc_sites(syn, declust_bp = 0, min_strand_reads = -1, verbose = FALSE),
                silent = TRUE), "try-error"))

# On the real table the filter must leave nothing below the threshold behind,
# and what it removes must sit at low donor frequency, where the skew is.
sf <- qc_sites(sites, min_weaker_strand_frac = 0.10, verbose = FALSE)
tot_f <- sf$donor_alt_fwd + sf$donor_alt_rev
wk_f  <- pmin(sf$donor_alt_fwd, sf$donor_alt_rev)
ok("no surviving site has under 10% of donor variant reads on the weaker strand",
   all(wk_f[tot_f > 0] / tot_f[tot_f > 0] >= 0.10))
cand <- function(x) { d <- vb_candidate_sites(x, 20); d[d$donor_af >= 0.01 & d$donor_af <= 0.99, ] }
c0 <- cand(sites); c1 <- cand(sf)
lost <- nrow(c0) - nrow(c1)
cat(sprintf("   strand 10%%: %d -> %d candidate sites (%d lost)\n", nrow(c0), nrow(c1), lost))
ok("the strand filter removes candidate sites but not all of them",
   lost > 0 && nrow(c1) > 0.5 * nrow(c0))
ok("losses concentrate below 25% donor frequency",
   mean(c0$donor_af < 0.25) < mean((c0$donor_af < 0.25)[!paste(c0$pair_id, c0$pos) %in%
                                                        paste(c1$pair_id, c1$pos)]))

# --- recurrence rule: leave-one-pair-out, keyed on chrom and pos ---
# Synthetic cohort, so the boundary is checked exactly. Position c1:100 is
# polymorphic in P1..P6; P7 has a row there but outside the band, so it does
# not contribute. c1:200 is polymorphic in P1,P2 only. c2:100 is polymorphic in
# P1,P2 only and must not pool with c1:100.
mk <- function(pair, chrom, pos, af)
  data.frame(pair_id = pair, chrom = chrom, pos = pos, ref = "A", alt = "G",
             called_in_donor = TRUE, mask_pe_ppe = FALSE,
             donor_depth = 100L, recipient_depth = 100L, donor_alt = 20L,
             donor_af = af, stringsAsFactors = FALSE)
syn2 <- do.call(rbind, c(
  lapply(sprintf("P%d", 1:6), mk, chrom = "c1", pos = 100L, af = 0.20),
  list(mk("P7", "c1", 100L, 0.99)),
  lapply(c("P1", "P2"),       mk, chrom = "c1", pos = 200L, af = 0.20),
  lapply(c("P1", "P2"),       mk, chrom = "c2", pos = 100L, af = 0.20)))
ok("synthetic recurrence cohort built", nrow(syn2) == 11)

r5 <- qc_sites(syn2, declust_bp = 0, drop_recurrent = TRUE, recurrent_min_pairs = 5, verbose = FALSE)
ok("k=5: the 6 polymorphic pairs each see 5 others and are dropped",
   !any(r5$chrom == "c1" & r5$pos == 100))
ok("k=5: c1:200 and c2:100 survive", nrow(r5) == 4)
r6 <- qc_sites(syn2, declust_bp = 0, drop_recurrent = TRUE, recurrent_min_pairs = 6, verbose = FALSE)
ok("k=6: leave-one-out keeps the 6 polymorphic pairs, drops the non-contributor",
   nrow(r6) == 10 && !("P7" %in% r6$pair_id))
ok("positions on a second chromosome are not pooled",
   all(c("P1", "P2") %in% r5$pair_id[r5$chrom == "c2"]))
r7 <- qc_sites(syn2, declust_bp = 0, drop_recurrent = TRUE, recurrent_min_pairs = 7, verbose = FALSE)
ok("k above the cohort size drops nothing", nrow(r7) == 11)

# Real table: leave-one-out is strictly more permissive than the old
# position-level count, because a contributing pair now sees one fewer pair.
qr <- qc_sites(sites, mask_bed = NULL, declust_bp = 0, af_range = OLD_W,
               drop_recurrent = TRUE,
               recurrent_min_pairs = 5, exclude_pairs = "COL_006", verbose = FALSE)
ok("leave-one-out recurrence keeps 397 sites at k = 5",
   nb_fit_bb(qr, min_donor_af = OLD_W[1], max_donor_af = OLD_W[2])$n_sites == 397)
ok("and leaves Nb at 18",
   nb_fit_bb(qr, min_donor_af = OLD_W[1], max_donor_af = OLD_W[2])$nb == 18)

# --- asymmetric donor-frequency bound in the ViralBottleneck path ---
# The package's variant_calling threshold is symmetric, so it cannot drop the
# near-fixed end on its own. max_donor_af is the caller's side of that.
ok("vb_select_sites default is a no-op",
   identical(nrow(vb_select_sites(sites)), nrow(vb_select_sites(sites, max_donor_af = 1))))
v95 <- vb_select_sites(sites, max_donor_af = 0.95)
ok("max_donor_af = 0.95 keeps nothing above 0.95", all(v95$donor_af <= 0.95, na.rm = TRUE))
ok("max_donor_af = 0.95 drops only the near-fixed end",
   nrow(v95) == sum(!is.na(vb_select_sites(sites)$donor_af) &
                      vb_select_sites(sites)$donor_af <= 0.95))
cand95 <- vb_candidate_sites(sites, 20, max_donor_af = 0.95)
maf95  <- pmin(cand95$donor_af, 1 - cand95$donor_af)
ok("vb_candidate_sites threads the bound: 3774 sites at 0.95 and maf >= 0.01",
   sum(maf95 >= 0.01) == 3774)
# Above 1 - variant_calling the package's own threshold already binds, so the
# argument is inert there. This is why the sweep grid must not cross the two.
c0 <- vb_candidate_sites(sites, 20); m0 <- pmin(c0$donor_af, 1 - c0$donor_af)
ok("the bound is inert above 1 - variant_calling",
   sum(m0 >= 0.05) == sum(maf95 >= 0.05))

# --- Nb search bound: wider grid, and the bound treated as censoring ---
ok("nb_grid_wide extends nb_grid_default rather than replacing it",
   all(nb_grid_default %in% nb_grid_wide) && max(nb_grid_wide) == 1000)
rn <- nb_fit_bb(sites, nb_grid = nb_grid_default, min_donor_af = OLD_W[1], max_donor_af = OLD_W[2])
rw <- nb_fit_bb(sites, nb_grid = nb_grid_wide, min_donor_af = OLD_W[1], max_donor_af = OLD_W[2])
ok("the old grid left 5 pairs unbounded", rn$n_pairs_unbounded == 5)
ok("the wider grid bounds all of them", rw$n_pairs_unbounded == 0)
ok("an unbounded pair is kept out of the per-pair summary",
   rn$nb_pair_max < max(nb_grid_default))
ok("widening the grid does not move the pooled estimate", rn$nb == rw$nb)
ok("the pooled fit is bounded on the wide grid", isFALSE(rw$nb_unbounded))
# Unbounded pairs stay in nb_pair so a per-pair table can show them rather than
# hide them; only the summary statistics exclude them.
ok("unbounded pairs are still listed in nb_pair",
   sum(rn$nb_pair >= max(nb_grid_default), na.rm = TRUE) == 4)

# The identifiability test reads the profile likelihood, not the argmax. A
# likelihood can peak at a low Nb and never fall away, which an argmax test
# cannot see: in the cluster-blocked fit 3 pairs sit on the last grid point
# while 13 fail to exclude it.
rc <- nb_fit_bb(sites, blocks = "cluster", min_donor_af = OLD_W[1], max_donor_af = OLD_W[2])
ok("cluster-blocked fit: 13 pairs unbounded, far more than sit at the grid end",
   rc$n_pairs_unbounded == 13 &&
     sum(rc$nb_pair >= max(nb_grid_wide), na.rm = TRUE) == 3)
ok("a pair peaking at low Nb can still be unbounded",
   rc$nb_pair[["COL_024"]] < 20 && rc$n_pairs_unbounded > 3)
ok("a looser margin cannot flag more pairs than a stricter one",
   nb_fit_bb(sites, blocks = "cluster", ll_margin = 0.5,
             min_donor_af = OLD_W[1], max_donor_af = OLD_W[2])$n_pairs_unbounded <=
     rc$n_pairs_unbounded)
# Regression: compare_qc() flattens the estimator's list into a data.frame and
# drops only nb_pair, so every other field has to stay length one.
ok("compare_qc still flattens to one row per config",
   nrow(compare_qc(sites, list(a = list(), b = list(exclude_pairs = "COL_006")))) == 2)

# --- comparison harness reproduces the ad-hoc numbers from the diagnostics ---
hot <- recurrent_regions(sites, min_pairs = 5, merge_gap = 500, af_range = OLD_W)
cmp <- do.call(compare_qc, c(list(sites, with_old_w(qc_config_default(hot))), OLD_FIT))
cat("\n"); print(cmp, row.names = FALSE)
ok("'No exclusions' reproduces Nb = 19",   cmp$nb[cmp$config == "No exclusions"] == 19)
ok("'Drop mixed pair' reproduces Nb = 22",  cmp$nb[cmp$config == "Drop mixed pair"] == 22)
ok("'Recurrence rule' reproduces Nb = 18",
   cmp$nb[cmp$config == "Recurrence rule\n+ drop pair"] == 18)
ok("config names are unique after renaming", !anyDuplicated(cmp$config))
ok("every default config was run", nrow(cmp) == 5)
ok("no pair is spuriously reported at Nb = 1",
   !any(do.call(compare_qc_per_pair,
                c(list(sites, with_old_w(qc_config_default(hot))), OLD_FIT))$nb == 1,
        na.rm = TRUE))

# --- threshold sweep returns one row per config x threshold ---
th <- compare_qc_threshold(sites, qc_config_default(hot)[c(1, 4)],
                           thresholds = c(0.02, 0.05))
ok("compare_qc_threshold: 2 configs x 2 thresholds = 4 rows", nrow(th) == 4)
ok("threshold sweep site counts fall as the cutoff rises",
   all(tapply(th$n_sites, th$config, function(x) x[1] >= x[2])))

# --- regression: config names carry a line break for axis labels; a raw
#     newline in a TSV field splits the row and the file will not read back ---
tmp <- file.path(tempdir(), "qc_rt")
res <- write_qc_comparison(sites, qc_config_default(hot), out_dir = tmp, mask_bed = hot)
back <- read.delim(file.path(tmp, "qc_comparison.tsv"))
ok("comparison TSV reads back with one row per config",
   nrow(back) == length(qc_config_default(hot)))
ok("no config name reaches a TSV with a newline in it",
   !any(grepl("[\r\n]", back$config)))
th2 <- compare_qc_threshold(sites, qc_config_default(hot)[c(1, 4)], thresholds = c(0.05))
ok("flatten_config strips the break", !any(grepl("[\r\n]", flatten_config(th2)$config)))
ok("sweep tables carry the interval columns",
   all(c("nb_lo", "nb_hi") %in% names(th2)))

# --- per-pair site counts from the sweep wrapper ---
# The package prints one "<n> sites were used" line per pair, in row order.
# Summing them and recycling one value reported the all-pairs total against
# every pair. Needs the package, so skip cleanly without it.
if (requireNamespace("ViralBottleneck", quietly = TRUE)) {
  s3 <- sites[sites$pair_id %in% c("COL_001", "COL_002", "COL_003"), ]
  pp3 <- vb_run_quiet(s3, variant_calling = 0.05, pooled = FALSE, Nbmax = 30)
  ok("per-pair run returns one row per pair", nrow(pp3) == 3)
  ok("each pair gets its own site count, not the total",
     length(unique(pp3$n_sites_used)) == 3 && !anyNA(pp3$n_sites_used))
  po3 <- vb_run_quiet(s3, variant_calling = 0.05, pooled = TRUE, Nbmax = 30)
  ok("pooled site count exceeds every per-pair count",
     po3$n_sites_used[1] > max(pp3$n_sites_used))
  cat(sprintf("   per-pair sites: %s;  pooled: %d\n",
              paste(pp3$n_sites_used, collapse = ", "), po3$n_sites_used[1]))
} else {
  cat("   ViralBottleneck not installed, skipping sweep-wrapper checks\n")
}

# ---- linkage: polarisation and clone blocks ----

sites <- read_bb_sites("../results/bb_sites.tsv")
hot <- recurrent_regions(sites, min_pairs = 5, merge_gap = 500, af_range = OLD_W)
s <- qc_sites(sites, mask_bed = hot, af_range = OLD_W,
               exclude_pairs = "COL_006", verbose = FALSE)

# 1. polarisation leaves the site set and the model invariant
sp <- polarize_sites(s, verbose = FALSE)
d1 <- as_bb_input(s,  min_donor_af = .05, max_donor_af = .95, T = .01)
d2 <- as_bb_input(sp, min_donor_af = .05, max_donor_af = .95, T = .01)
ok("polarise keeps the same number of sites", nrow(d1) == nrow(d2))
ok("polarise maps the frequency window onto itself", all(d2$nu_D <= 0.5 + 1e-9))
f1 <- fit_bb(d1, T = .01); f2 <- fit_bb(d2, T = .01)
ok(sprintf("polarise leaves Nb unchanged (%g vs %g)",
           summarise_fit(f1)$nb_hat, summarise_fit(f2)$nb_hat),
   summarise_fit(f1)$nb_hat == summarise_fit(f2)$nb_hat)

# 2. singleton blocks reduce exactly to the site-wise likelihood
d3 <- assign_clones(d1, "none")
f3 <- fit_bb(d3, T = .01, blocks = TRUE)
ok("singleton blocks == site_loglik", isTRUE(all.equal(f1$ll, f3$ll, tolerance = 1e-9)))

# 3. block counts collapse in the expected order
for (m in c("none", "cluster", "pair")) {
  dd <- assign_clones(d2, m)
  cat(sprintf("   %-8s blocks: %4d  (sites %d, pairs %d)\n", m, n_blocks(dd),
              nrow(dd), length(unique(dd$pair))))
}
ok("none > cluster > pair in block count",
   n_blocks(assign_clones(d2,"none")) > n_blocks(assign_clones(d2,"cluster")) &&
   n_blocks(assign_clones(d2,"cluster")) >= n_blocks(assign_clones(d2,"pair")))

# 4. the mixed-infection pair collapses to few blocks once polarised
s6 <- polarize_sites(sites[sites$pair_id == "COL_006", ], verbose = FALSE)
d6 <- assign_clones(as_bb_input(s6, min_donor_af=.05, max_donor_af=.95, T=.01), "cluster")
cat(sprintf("   COL_006: %d sites -> %d blocks\n", nrow(d6), n_blocks(d6)))
ok("COL_006 collapses to a handful of blocks", n_blocks(d6) <= 10)


# ------------------------------------------------------------------------------
# at_baseline(): the slice behind every marginal panel in plot_filter_grid.R
#
# This holds three axes at the baseline and frees the fourth. The recurrence
# axis stores "off" as NA, so a plain == comparison silently drops the off row
# and every recurrence panel would then be drawn without its own baseline. The
# NA case is the reason these checks exist.
# ------------------------------------------------------------------------------
cat("\n-- at_baseline --\n")
source("plot_filter_grid.R")

g <- expand.grid(max_donor_af = c(1, 0.95, 0.5), strand = c(0, 0.1),
                 recur_k = c(NA, 5, 10), threshold = c(0.005, 0.01),
                 blocks = c("none", "cluster", "pair"),
                 stringsAsFactors = FALSE)
g$nb <- seq_len(nrow(g))

bl <- at_baseline(g, character(0))
ok("at_baseline with no free axis = one row per linkage", nrow(bl) == 3)
ok("at_baseline picks the off/1.00/0/1% cell",
   all(bl$max_donor_af == 1 & bl$strand == 0 & is.na(bl$recur_k) & bl$threshold == 0.01))

fr <- at_baseline(g, "recur_k")
ok("recurrence axis keeps all three settings including off", nrow(fr) == 9)
ok("recurrence axis keeps the NA row", any(is.na(fr$recur_k)))
ok("recurrence axis holds the other three fixed",
   all(fr$max_donor_af == 1 & fr$strand == 0 & fr$threshold == 0.01))

fm <- at_baseline(g, "max_donor_af")
ok("AF axis keeps all three windows", nrow(fm) == 9 && length(unique(fm$max_donor_af)) == 3)
ok("AF axis holds recurrence at off", all(is.na(fm$recur_k)))

ft <- at_baseline(g, "threshold")
ok("threshold axis keeps both thresholds", nrow(ft) == 6)


# ------------------------------------------------------------------------------
# max_donor_af is inert once sites are polarised, and says so
#
# polarize_sites() folds donor frequencies above 0.5, so a blocked fit cannot
# see any window at or above 0.5. That is the right behaviour (ref/alt comes
# from H37Rv and carries no within-host meaning), but silent inertness is how a
# sweep ends up reporting five identical rows as though they were five settings.
# ------------------------------------------------------------------------------
cat("\n-- max_donor_af under polarisation --\n")
sq <- qc_sites(sites, af_range = c(0.05, 1), verbose = FALSE)
w  <- NULL
r_tight <- withCallingHandlers(
  nb_fit_bb(sq, T = 0.01, max_donor_af = 0.5, blocks = "cluster"),
  warning = function(e) { w <<- conditionMessage(e); invokeRestart("muffleWarning") })
r_open  <- nb_fit_bb(sq, T = 0.01, max_donor_af = 1, blocks = "cluster")
ok("blocked fit warns that max_donor_af is inert",
   !is.null(w) && grepl("no effect", w) && grepl("min_donor_af", w))
ok("blocked fit with 0.5 == blocked fit with 1.0",
   r_tight$n_sites == r_open$n_sites && identical(r_tight$nb, r_open$nb))

w2 <- NULL
r_site <- withCallingHandlers(
  nb_fit_bb(sq, T = 0.01, max_donor_af = 0.5, blocks = "none"),
  warning = function(e) { w2 <<- conditionMessage(e); invokeRestart("muffleWarning") })
ok("site-wise fit does not warn", is.null(w2))
ok("site-wise fit is not inert: 0.5 differs from 1.0",
   r_site$n_sites != nb_fit_bb(sq, T = 0.01, max_donor_af = 1, blocks = "none")$n_sites)


# ---- shipped artefact masks are the default ----------------------------------
# Added when Seraphin 2026 Table S3 and Marin 2022 RLC became the default stack.
mb <- read_mask_bed(default_mask_paths())
ok("default stack has both sources",     length(unique(mb$source)) == 2)
ok("Seraphin contributes 45 positions",
   sum(mb$source == "seraphin2026_recurrent.bed.gz") == 45)
ok("Marin RLC contributes 773 regions",
   sum(mb$source == "marin2022_rlc.bed.gz") == 773)
ok("the Seraphin part is all single-base",
   all(mb$end[mb$source == "seraphin2026_recurrent.bed.gz"] -
       mb$start[mb$source == "seraphin2026_recurrent.bed.gz"] == 1))
ok("default stack is on H37Rv",          all(mb$chrom == "NC_000962.3"))
ok("the off-by-default lowPmap variant is shipped too",
   file.exists(asset_path("marin2022_rlc_lowpmap.bed.gz")))
ok("a path vector reads as one stacked BED",
   nrow(read_mask_bed(default_mask_paths())) ==
   sum(vapply(default_mask_paths(), function(p) nrow(read_mask_bed(p)), numeric(1))))
local({
  s <- data.frame(pair_id = "P1", chrom = "NC_000962.3",
                  pos = c(580772L, 999999L), ref = "A", alt = "G",
                  donor_depth = 400L, donor_alt = 60L, donor_af = 0.15,
                  donor_alt_fwd = 30L, donor_alt_rev = 30L,
                  recipient_depth = 300L, recipient_alt = 30L, recipient_af = 0.10,
                  recipient_alt_fwd = 15L, recipient_alt_rev = 15L,
                  mask_pe_ppe = FALSE, called_in_donor = TRUE,
                  stringsAsFactors = FALSE)
  d <- qc_sites(s, verbose = FALSE)
  ok("a Seraphin position is dropped by default", !(580772L %in% d$pos))
  ok("a neighbouring position is kept",            999999L %in% d$pos)
  ok("mask_bed = NULL switches it off",
     580772L %in% qc_sites(s, mask_bed = NULL, verbose = FALSE)$pos)
})

# ---- within-pair proximity de-clustering ------------------------------------
local({
  mk <- function(pair, pos) data.frame(
    pair_id = pair, chrom = "NC_000962.3", pos = as.integer(pos), ref = "A", alt = "G",
    donor_depth = 400L, donor_alt = 60L, donor_af = 0.15,
    donor_alt_fwd = 30L, donor_alt_rev = 30L,
    recipient_depth = 300L, recipient_alt = 30L, recipient_af = 0.10,
    recipient_alt_fwd = 15L, recipient_alt_rev = 15L,
    mask_pe_ppe = FALSE, called_in_donor = TRUE, stringsAsFactors = FALSE)
  # 1,000,000 and 1,000,010 are 10 bp apart; 2,000,000 is isolated.
  s <- rbind(mk("P1", 1000000), mk("P1", 1000010), mk("P1", 2000000))
  d <- qc_sites(s, mask_bed = NULL, verbose = FALSE)
  ok("both members of a close pair are dropped",
     !any(c(1000000L, 1000010L) %in% d$pos))
  ok("an isolated candidate survives de-clustering", 2000000L %in% d$pos)
  ok("declust_bp = 0 switches it off",
     nrow(qc_sites(s, mask_bed = NULL, declust_bp = 0, verbose = FALSE)) == 3)
  ok("a gap wider than declust_bp is kept",
     nrow(qc_sites(s, mask_bed = NULL, declust_bp = 5, verbose = FALSE)) == 3)
  # same two positions, but one in each pair: neither has a neighbour of its own
  s2 <- rbind(mk("P1", 1000000), mk("P2", 1000010))
  ok("clustering is detected per pair, not pooled",
     nrow(qc_sites(s2, mask_bed = NULL, verbose = FALSE)) == 2)
})

# ---- polarisation moves the strand counts with the allele -------------------
# Before ref strand counts existed this could not be done at all, and the
# strand-bias filter judged whichever allele the pipeline happened to call alt.
ps <- data.frame(pair_id = "P1", chrom = "c1", pos = 1L, ref = "A", alt = "G",
                 donor_ref = 10, donor_alt = 90, donor_depth = 100, donor_af = 0.9,
                 donor_ref_fwd = 6,  donor_ref_rev = 4,
                 donor_alt_fwd = 50, donor_alt_rev = 40,
                 recipient_ref = 50, recipient_alt = 50, recipient_depth = 100,
                 recipient_af = 0.5,
                 recipient_ref_fwd = 25, recipient_ref_rev = 25,
                 recipient_alt_fwd = 25, recipient_alt_rev = 25,
                 donor_prefilter = TRUE, donor_k_min = 3,
                 called_in_donor = TRUE, stringsAsFactors = FALSE)
pf <- polarize_sites(ps, verbose = FALSE)
ok("polarise swaps the donor strand counts with the alleles",
   pf$donor_alt_fwd == 6 && pf$donor_alt_rev == 4 &&
   pf$donor_ref_fwd == 50 && pf$donor_ref_rev == 40)
ok("polarise leaves strand counts summing to their own allele",
   pf$donor_alt_fwd + pf$donor_alt_rev == pf$donor_alt &&
   pf$donor_ref_fwd + pf$donor_ref_rev == pf$donor_ref)
ok("polarise drops the pre-filter flag, which is not symmetric",
   !"donor_prefilter" %in% names(pf))
ok("polarise keeps k_min and called_in_*, which are",
   pf$donor_k_min == 3 && isTRUE(pf$called_in_donor))

cat(sprintf("\n%d passed, %d failed\n", pass, fail))
if (fail > 0) quit(status = 1)
