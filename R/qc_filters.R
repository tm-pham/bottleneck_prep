# ------------------------------------------------------------------------------
# qc_filters.R
#
# Switchable site/pair exclusions, applied in R so they can be compared before
# anything is promoted into the Nextflow pipeline.
#
# Two exclusions are on offer, and they are independent switches:
#
#   mask_bed        drop sites inside given regions. Defaults to
#                   assets/seraphin2026_recurrent.bed.gz, the 45 positions
#                   Seraphin et al. 2026 masked as reference-mapping artefacts
#                   in a Ghanaian cohort (their Table S3). That list is external
#                   to this cohort, which is the point: a mask read off the data
#                   being analysed cannot also justify the analysis. Pass NULL
#                   to switch it off, or your own BED (IS elements, rRNA,
#                   low-mappability windows, or recurrent_regions() output) to
#                   replace it.
#   exclude_pairs   drop whole pairs. Use this for mixed infections, where the
#                   donor carries two strains and the single-source assumption
#                   behind the estimator fails.
#
#   drop_recurrent  the count-based alternative to mask_bed: drop a pair's site
#                   when >= recurrent_min_pairs OTHER pairs are polymorphic at
#                   the same position. The count is leave-one-pair-out, so a
#                   pair's own datum never justifies dropping that pair's datum.
#                   Still threshold-sensitive, and still read off the same
#                   cohort, so prefer mask_bed for a headline number and use
#                   this to show the two agree. recurrent_regions() is not
#                   leave-one-out and should not be: a region mask is a claim
#                   about the reference, applied to everyone alike.
#
#   declust_bp      within-pair proximity de-clustering: drop a candidate site
#                   that lies within this many bp of another candidate site in
#                   the same pair. Independent point mutations in a 4.4 Mb
#                   genome essentially never land that close, whereas one
#                   misaligned read stack yields several apparent SNVs in a
#                   narrow window at once, so proximity is the signature of a
#                   single alignment error. Defaults to 20 bp, matching Seraphin
#                   2026; Colangeli 2020 used 12 bp via MTBseq, which cites
#                   Walker 2013, and on this cohort the two give the same
#                   estimate. 0 switches it off.
#
#                   Two deliberate deviations from Seraphin. They de-cluster per
#                   specimen and then remove the clustered position from every
#                   specimen; we detect and remove per pair, so one pair's
#                   artefact cannot delete another pair's datum. That matches
#                   the leave-one-out principle in drop_recurrent below. And the
#                   neighbour set is the candidate band (af_range, min_depth),
#                   not every row, because a position nobody would call is not
#                   evidence that its neighbour is an artefact.
#
#   min_weaker_strand_frac / min_strand_reads
#                   drop sites whose donor variant reads sit on one strand.
#                   A real variant is sampled by reads in both orientations, so
#                   all-on-one-strand support is the signature of a systematic
#                   caller or alignment error. In this cohort 62% of donor sites
#                   at 1-5% frequency have every variant read on one strand, and
#                   that holds at 60% among the 967 such sites with at least
#                   five variant reads, where one-strandedness is not forced by
#                   low counts. Reported Mtb within-host work uses a 10% weaker-
#                   strand fraction; min_strand_reads is the simpler "at least k
#                   reads each way" form. Both default to off.
#
# Interval convention matches bin/build_bb_table.R exactly: a BED line covers
# (start, end], so a single position p is start = p - 1, end = p. Keeping the
# convention identical means an R-side mask and the same BED handed to
# --mask_bed later give the same rows.
#
# Usage:
#   source("as_bb_input.R"); source("viralbottleneck.R")
#   source("site_breakdown.R"); source("qc_filters.R")
#   sites <- read_bb_sites("../results/bb_sites.tsv")
#
#   # 1. derive a candidate mask from the recurrence diagnostic, inspect it
#   hot <- recurrent_regions(sites, min_pairs = 5, merge_gap = 500)
#   write_mask_bed(hot, "../assets/H37Rv_hotspots.bed")
#
#   # 2. apply it, toggled
#   qc <- qc_sites(sites, mask_bed = hot, exclude_pairs = "COL_006")
#
#   # 3. compare configurations side by side
#   source(".../code/simulation/R/estimate.R")          # fit_bb, summarise_fit
#   cmp <- compare_qc(sites, qc_config_default(hot))
#   print(cmp)
# ------------------------------------------------------------------------------


# ---- mask BED input/output ---------------------------------------------------

# Reads a 3+ column BED, gzipped or not. Extra columns are kept but ignored by
# in_mask(); only chrom/start/end are required.
# The default artefact masks. Both are published, derived outside this cohort,
# and they catch different things, so they are applied together:
#
#   seraphin2026_recurrent.bed.gz  Seraphin et al. 2026 Table S3: 45 single
#     positions that recurred at 10-40% MAF across unrelated Ghanaian patients.
#     Minority-frequency artefacts, which is the frequency range we work in.
#
#   marin2022_rlc.bed.gz  Marin et al. 2022 refined low-confidence regions
#     (their Supplementary File S13, AF13): 773 regions, 177 kb, 4.0% of the
#     genome, from 36 clinical isolates sequenced with both Illumina and PacBio
#     and spanning lineages 1-6 and 8. Where short reads disagree with a
#     long-read assembly. Cross-lineage by construction, which is the test
#     Seraphin's pipeline applies and a single-lineage cohort cannot run.
#     Benchmarked on consensus calling, so it is a lower bound for minority
#     calling; that is why it catches only about half of Seraphin's positions.
#
# Not included: marin2022_rlc_lowpmap.bed.gz (their AF14, RLC plus low pileup
# mappability, 6.3% of the genome) is also shipped but off by default. It costs
# 52% of analysable rows on its own and pushes the largest pair from 18% to 31%
# of the surviving evidence, which this cohort cannot afford. Use it as a
# sensitivity check, not as a default.
ARTIFACT_MASK_FILES <- c("seraphin2026_recurrent.bed.gz", "marin2022_rlc.bed.gz")

# assets/ sits above R/, and scripts here are run from either place.
asset_path <- function(file) {
  for (p in c(file.path("..", "assets", file), file.path("assets", file))) {
    if (file.exists(p)) return(p)
  }
  stop("cannot find assets/", file, ": run from R/ or the repository root, ",
       "or pass mask_bed explicitly", call. = FALSE)
}

default_mask_paths <- function(files = ARTIFACT_MASK_FILES) {
  unname(vapply(files, asset_path, character(1)))
}

# Several paths are read and stacked, so masks from different sources can be
# applied as one. The source column records which file each region came from,
# which is what qc_sites() reports.
read_mask_bed <- function(path) {
  one <- function(p) {
    con <- if (grepl("\\.gz$", p)) gzfile(p) else p
    # Comment, track and browser lines all dropped, matching bin/scan_pileup.sh
    # and bin/build_bb_table.R: read as data, a track line becomes a region with
    # no coordinates.
    ln <- readLines(con, warn = FALSE)
    ln <- ln[!grepl("^(#|track|browser)", ln)]
    if (!length(ln)) stop("mask BED has no regions: ", p)
    bed <- read.delim(text = paste(ln, collapse = "\n"), header = FALSE,
                      stringsAsFactors = FALSE)
    if (ncol(bed) < 3) stop("mask BED needs at least chrom/start/end: ", p)
    bed <- bed[, 1:3]
    names(bed) <- c("chrom", "start", "end")
    bed$start  <- as.integer(bed$start)
    bed$end    <- as.integer(bed$end)
    bed$source <- basename(p)
    bed
  }
  do.call(rbind, lapply(path, one))
}

write_mask_bed <- function(bed, path) {
  stopifnot(all(c("chrom", "start", "end") %in% names(bed)))
  bed <- bed[order(bed$chrom, bed$start), ]
  write.table(bed, path, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE)
  message(sprintf("wrote %d regions covering %d bp to %s",
                  nrow(bed), sum(bed$end - bed$start), path))
  invisible(path)
}

# Merges overlapping and abutting regions, per chromosome. Under the (start,
# end] convention (1, 5] and (5, 9] are adjacent, so they merge when the next
# start is <= the running end.
merge_regions <- function(bed) {
  if (is.null(bed) || !nrow(bed)) {
    return(data.frame(chrom = character(0), start = integer(0), end = integer(0),
                      stringsAsFactors = FALSE))
  }
  bed <- bed[order(bed$chrom, bed$start), c("chrom", "start", "end")]
  parts <- lapply(split(seq_len(nrow(bed)), bed$chrom), function(i) {
    s <- bed$start[i]; e <- bed$end[i]
    # a new region starts where it does not touch the running maximum end
    new_run <- c(TRUE, s[-1] > cummax(e)[-length(e)])
    run <- cumsum(new_run)
    data.frame(chrom = bed$chrom[i][1],
               start = as.integer(tapply(s, run, min)),
               end   = as.integer(tapply(e, run, max)),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}


# TRUE for positions inside the mask. Same test as build_bb_table.R
# (start < pos <= end) but vectorised: regions are merged to disjoint intervals
# per chromosome, then located with findInterval, so cost is n log m rather
# than n * m. That matters once the BED grows past a few hundred regions.
in_mask <- function(chrom, pos, bed) {
  pos <- as.integer(pos)
  hit <- logical(length(pos))
  if (is.null(bed) || !nrow(bed)) return(hit)
  m <- merge_regions(bed)
  for (ch in unique(chrom)) {
    b <- m[m$chrom == ch, ]
    if (!nrow(b)) next
    i <- which(chrom == ch)
    # largest region with start <= pos - 1, i.e. start < pos
    j <- findInterval(pos[i] - 1L, b$start)
    ok <- j > 0
    hit[i[ok]] <- pos[i][ok] <= b$end[j[ok]]
  }
  hit
}


# ---- deriving a candidate mask from the recurrence diagnostic ----------------

# Positions polymorphic in >= min_pairs pairs, as site_breakdown() defines them,
# returned as a BED. merge_gap joins positions within that many bp into one
# region, which is the point: recurrent positions cluster in a few windows, and
# masking the window is the mechanism-based filter. pad widens every region.
#
# Inspect the result before using it. Masking a window is a claim that the
# window is unmappable, not merely that it was polymorphic here.
recurrent_regions <- function(sites,
                              min_pairs  = 5,
                              af_range   = DONOR_AF_WINDOW,
                              min_depth  = 20,
                              merge_gap  = 0,
                              pad        = 0,
                              exclude_pe_ppe     = TRUE,
                              require_donor_call = TRUE) {
  d <- vb_candidate_sites(sites, min_depth, exclude_pe_ppe, require_donor_call)
  d <- d[d$donor_af >= af_range[1] & d$donor_af <= af_range[2], ]
  if (!nrow(d)) stop("no intermediate-frequency sites after filtering")

  n_pairs <- tapply(d$pair_id, list(d$chrom, d$pos), function(x) length(unique(x)))
  idx <- which(!is.na(n_pairs) & n_pairs >= min_pairs, arr.ind = TRUE)
  if (!nrow(idx)) {
    warning("no positions reach min_pairs = ", min_pairs, call. = FALSE)
    return(data.frame(chrom = character(0), start = integer(0), end = integer(0)))
  }
  pos <- data.frame(chrom = rownames(n_pairs)[idx[, 1]],
                    pos   = as.integer(colnames(n_pairs)[idx[, 2]]),
                    n_pairs = as.integer(n_pairs[idx]),
                    stringsAsFactors = FALSE)
  pos <- pos[order(pos$chrom, pos$pos), ]

  # one BED line per position, widened, then merged across merge_gap
  bed <- data.frame(chrom = pos$chrom,
                    start = pos$pos - 1L - as.integer(pad),
                    end   = pos$pos + as.integer(pad),
                    stringsAsFactors = FALSE)
  bed$start <- pmax(bed$start, 0L)
  if (merge_gap > 0) bed$end <- bed$end + as.integer(merge_gap)
  bed <- merge_regions(bed)
  if (merge_gap > 0) bed$end <- bed$end - as.integer(merge_gap)

  # annotate each region with what it absorbed, for the inspection step
  bed$n_positions <- vapply(seq_len(nrow(bed)), function(i)
    sum(pos$chrom == bed$chrom[i] & pos$pos > bed$start[i] & pos$pos <= bed$end[i]),
    integer(1))
  bed$max_pairs <- vapply(seq_len(nrow(bed)), function(i) {
    k <- pos$chrom == bed$chrom[i] & pos$pos > bed$start[i] & pos$pos <= bed$end[i]
    if (any(k)) max(pos$n_pairs[k]) else NA_integer_
  }, integer(1))
  bed[order(-bed$n_positions, bed$chrom, bed$start), ]
}


# ---- the switchable filter ---------------------------------------------------

# Applies the exclusions and returns `sites` with rows removed, so the result
# drops into as_bb_input(), run_viralbottleneck() or site_breakdown() unchanged.
# Every switch defaults to off: qc_sites(sites) returns sites untouched.
#
# mask_bed may be a path or a data frame from recurrent_regions().
#
# Order matters and is fixed here: pairs are dropped first, then regions, then
# the strand filter, then proximity de-clustering, then the recurrence rule.
# De-clustering precedes the recurrence count deliberately: most of what the
# recurrence rule finds on raw data is clustered calls, so counting first would
# measure clustering under another name (docs/filter_sensitivity.md section 3). So drop_recurrent counts pairs
# over the sites that survive the earlier switches, not over the full table. That is the defensible order,
# because the rule should describe the set being analysed, but it does make the
# count-based rule depend on which pairs you excluded. It is another reason to
# prefer a fixed region mask for the headline number.
qc_sites <- function(sites,
                     mask_bed            = default_mask_paths(),
                     exclude_pairs       = NULL,
                     drop_recurrent      = FALSE,
                     recurrent_min_pairs = 5,
                     af_range            = DONOR_AF_WINDOW,
                     min_depth           = 20,
                     declust_bp          = 20,
                     min_weaker_strand_frac = 0,
                     min_strand_reads       = 0,
                     verbose             = TRUE) {
  n0 <- nrow(sites); p0 <- length(unique(sites$pair_id))
  log <- list()

  # The weaker strand cannot hold more than half the reads, so anything above
  # 0.5 would silently drop every site. Fail loudly instead.
  if (min_weaker_strand_frac < 0 || min_weaker_strand_frac > 0.5) {
    stop("min_weaker_strand_frac must be in [0, 0.5]; the weaker strand cannot ",
         "carry more than half of the variant reads")
  }
  if (min_strand_reads < 0) stop("min_strand_reads must be >= 0")

  if (!is.null(exclude_pairs) && length(exclude_pairs)) {
    unknown <- setdiff(exclude_pairs, unique(sites$pair_id))
    if (length(unknown)) {
      warning("exclude_pairs not present in sites: ", paste(unknown, collapse = ", "),
              call. = FALSE)
    }
    drop <- sites$pair_id %in% exclude_pairs
    log$excluded_pairs <- sprintf("%d pairs, %d rows", length(unique(sites$pair_id[drop])), sum(drop))
    sites <- sites[!drop, ]
  }

  if (!is.null(mask_bed)) {
    bed <- if (is.character(mask_bed)) read_mask_bed(mask_bed) else mask_bed
    drop <- in_mask(sites$chrom, sites$pos, bed)
    log$masked_regions <- sprintf("%d regions, %d rows, %d positions",
                                  nrow(bed), sum(drop), length(unique(sites$pos[drop])))
    # Per source, so a stack of masks says which one is doing the work. Shares
    # overlap where masks do, so these need not sum to the total above.
    if (!is.null(bed$source) && length(unique(bed$source)) > 1) {
      for (s in unique(bed$source)) {
        ds <- in_mask(sites$chrom, sites$pos, bed[bed$source == s, ])
        log[[paste0("masked_by_", s)]] <-
          sprintf("%d regions, %d rows", sum(bed$source == s), sum(ds))
      }
    }
    sites <- sites[!drop, ]
  }

  if (min_weaker_strand_frac > 0 || min_strand_reads > 0) {
    fwd <- suppressWarnings(as.numeric(sites$donor_alt_fwd))
    rev <- suppressWarnings(as.numeric(sites$donor_alt_rev))
    tot <- fwd + rev
    weaker <- pmin(fwd, rev)
    # A row with no donor variant reads carries no strand evidence either way,
    # so the filter passes it over; the donor frequency window removes it.
    testable <- !is.na(tot) & tot > 0
    drop <- testable & (weaker / tot < min_weaker_strand_frac |
                        weaker < min_strand_reads)
    log$strand_filtered <- sprintf(
      "weaker strand < %g of reads or < %g reads: %d rows, %d positions",
      min_weaker_strand_frac, min_strand_reads,
      sum(drop), length(unique(sites$pos[drop])))
    sites <- sites[!drop, ]
  }

  if (declust_bp > 0) {
    # Unlike drop_recurrent, this runs by default, so it cannot insist on
    # called_in_donor: a table straight out of the pipeline has no such column.
    # Without it every candidate-band row is a potential neighbour, which is a
    # superset and so de-clusters slightly harder. The log says which was used.
    # Skipping a filter that moves the estimate would be worse than failing, so
    # a table missing what de-clustering needs is an error naming the way out.
    need <- c("pair_id", "chrom", "pos", "donor_depth", "recipient_depth",
              "donor_af", "mask_pe_ppe")
    miss <- setdiff(need, names(sites))
    if (length(miss)) {
      stop("de-clustering needs ", paste(miss, collapse = ", "),
           ", which this table does not have. Pass declust_bp = 0 to switch it ",
           "off, or use a full bb_sites.tsv.", call. = FALSE)
    }
    rdc <- "called_in_donor" %in% names(sites)
    d <- vb_candidate_sites(sites, min_depth, exclude_pe_ppe = TRUE,
                            require_donor_call = rdc)
    d <- d[d$donor_af >= af_range[1] & d$donor_af <= af_range[2], ]

    # A candidate is clustered when either neighbour in its own pair, along the
    # sorted positions, is within declust_bp. Both members of a close pair go.
    # Split by chromosome as well as pair: on a multi-contig reference two
    # sites with nearby coordinates on different contigs are not neighbours.
    cl <- unlist(lapply(split(seq_len(nrow(d)), list(d$pair_id, d$chrom),
                              drop = TRUE), function(ix) {
      ps <- sort(d$pos[ix]); o <- ix[order(d$pos[ix])]
      if (length(ps) < 2) return(integer(0))
      g    <- diff(ps)
      near <- rep(FALSE, length(ps))
      near[-length(ps)] <- near[-length(ps)] | g <= declust_bp
      near[-1]          <- near[-1]          | g <= declust_bp
      o[near]
    }), use.names = FALSE)

    key_cl  <- unique(paste(d$pair_id[cl], d$chrom[cl], d$pos[cl], sep = ":"))
    drop    <- paste(sites$pair_id, sites$chrom, sites$pos, sep = ":") %in% key_cl
    log$declustered <- sprintf(
      "within %d bp of another candidate in the same pair: %d rows, %d positions%s",
      declust_bp, sum(drop), length(unique(sites$pos[drop])),
      if (rdc) "" else " (neighbours = all candidate-band rows; no called_in_donor)")
    sites <- sites[!drop, ]
  }

  if (drop_recurrent) {
    d <- vb_candidate_sites(sites, min_depth, exclude_pe_ppe = TRUE, require_donor_call = TRUE)
    d <- d[d$donor_af >= af_range[1] & d$donor_af <= af_range[2], ]

    # Keyed on chrom and pos, matching recurrent_regions(). One chromosome here,
    # so this changes nothing today, but a bare position would silently pool
    # across contigs on any multi-contig reference.
    key_all <- paste(sites$chrom, sites$pos, sep = ":")
    key_d   <- paste(d$chrom, d$pos, sep = ":")

    # Leave-one-pair-out. The count that decides a row is taken over the OTHER
    # pairs only, so a pair's own datum never justifies dropping that pair's
    # datum. Without this the rule is circular: a position polymorphic in
    # exactly k pairs was dropped for all of them on the strength of a count
    # they each contributed to.
    np   <- tapply(d$pair_id, key_d, function(x) length(unique(x)))
    i    <- match(key_all, names(np))
    n_at <- ifelse(is.na(i), 0L, as.integer(np)[i])
    self <- paste(sites$pair_id, key_all) %in% paste(d$pair_id, key_d)
    loo  <- n_at - as.integer(self)

    drop <- loo >= recurrent_min_pairs
    log$dropped_recurrent <- sprintf(
      "%d rows, %d positions (>= %d other pairs polymorphic, leave-one-out)",
      sum(drop), length(unique(sites$pos[drop])), recurrent_min_pairs)
    sites <- sites[!drop, ]
  }

  if (verbose && length(log)) {
    message(sprintf("qc_sites: %d -> %d rows, %d -> %d pairs",
                    n0, nrow(sites), p0, length(unique(sites$pair_id))))
    for (nm in names(log)) message("  ", nm, ": ", log[[nm]])
  }
  attr(sites, "qc_log") <- log
  sites
}


# ---- comparison harness -----------------------------------------------------

# One row per configuration. `configs` is a named list; each element is a list
# of arguments for qc_sites(), so list() means "no exclusions". The name becomes
# the label in the output.
#
# estimator is a function(sites, ...) returning the fields below. Two are
# supplied: nb_fit_bb (needs code/simulation/R/estimate.R sourced) and
# nb_viralbottleneck (needs the ViralBottleneck package).
compare_qc <- function(sites, configs, estimator = nb_fit_bb, ..., verbose = FALSE) {
  rows <- lapply(names(configs), function(nm) {
    args <- configs[[nm]]
    args$verbose <- verbose
    s <- do.call(qc_sites, c(list(sites), args))
    message("compare_qc: ", nm)
    r <- estimator(s, ...)
    data.frame(config = nm, r[setdiff(names(r), "nb_pair")], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Per-pair estimates for each configuration, long format, for plotting or for
# the spread that the pooled interval hides.
compare_qc_per_pair <- function(sites, configs, estimator = nb_fit_bb, ..., verbose = FALSE) {
  rows <- lapply(names(configs), function(nm) {
    args <- configs[[nm]]; args$verbose <- verbose
    s <- do.call(qc_sites, c(list(sites), args))
    nb <- estimator(s, ...)$nb_pair
    if (is.null(nb) || !length(nb)) return(NULL)
    data.frame(config = nm, pair_id = names(nb), nb = as.numeric(nb),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, Filter(Negate(is.null), rows))
  rownames(out) <- NULL
  out
}

# ---- linkage: polarisation and clone blocks ---------------------------------

# Mtb is clonal, so the sites separating two strains in a host are one
# observation about the bottleneck, not many. block_loglik() in estimate.R
# marginalises once per block instead of once per site, but it needs a `clone`
# column, and on real data that has to be estimated. These two functions
# estimate it from donor allele frequency.

# A strain pair at mixing fraction p shows sites at BOTH p and 1 - p, depending
# on which strain carries the alt allele. They are one split, so they belong in
# one block, but block_loglik() takes a single frequency per block and would
# average them to 0.5. Polarising first, so alt always marks the minor strain,
# makes the block frequency meaningful.
#
# The bottleneck model is invariant to this relabelling: if j of Nb founders
# carry the alt, then Nb - j carry the ref, and Binom(j; Nb, nu) becomes
# Binom(Nb - j; Nb, 1 - nu). Flipping is done here, in site space, so that
# as_bb_input() censors the recipient on the polarised allele rather than on
# the original one.
#
# A symmetric donor-frequency window maps onto itself under the flip, so the
# surviving site set is unchanged. With an asymmetric window it would not be.
polarize_sites <- function(sites, verbose = TRUE) {
  flip <- !is.na(sites$donor_af) & sites$donor_af > 0.5
  if (verbose) message(sprintf("polarize_sites: flipped %d of %d rows", sum(flip), nrow(sites)))
  if (!any(flip)) return(sites)
  swap <- function(a, b) { tmp <- sites[[a]][flip]; sites[[a]][flip] <<- sites[[b]][flip]
                           sites[[b]][flip] <<- tmp }
  swap("ref", "alt")
  swap("donor_ref", "donor_alt")
  swap("recipient_ref", "recipient_alt")
  # Strand counts have to follow their allele, or the strand-bias filter judges
  # the allele that is no longer the minor one. Only tables built since ref
  # strand counts were added carry all four, so swap whichever are present.
  for (h in c("donor", "recipient")) for (s in c("fwd", "rev")) {
    a <- paste0(h, "_ref_", s); b <- paste0(h, "_alt_", s)
    if (all(c(a, b) %in% names(sites))) swap(a, b)
  }
  sites$donor_af[flip]     <- 1 - sites$donor_af[flip]
  sites$recipient_af[flip] <- 1 - sites$recipient_af[flip]
  # *_k_min depends only on depth, and called_in_* requires both alt and
  # depth - alt to clear it, so both survive a ref/alt swap unchanged. The
  # pre-filter flags do not: they test the alt count alone, so after the flip
  # they describe the allele that is no longer the minor one. Drop those.
  stale <- intersect(c("donor_prefilter", "recipient_prefilter"), names(sites))
  if (length(stale)) {
    if (verbose) message("polarize_sites: dropped ", paste(stale, collapse = ", "),
                         " (they describe the pre-flip allele); re-run call_sites()")
    sites <- sites[, setdiff(names(sites), stale), drop = FALSE]
  }
  sites
}

# Block id per site, as block_loglik() expects. Three assumptions, which
# bracket the truth rather than pinning it down:
#
#   "none"     every site its own block. Reduces exactly to site_loglik(), i.e.
#              the current behaviour, and assumes free recombination.
#   "cluster"  sites whose donor frequencies sit within `gap` of each other
#              form a block. The frequency-clustering estimate.
#   "pair"     every site in a pair is one block. Maximal linkage: the host
#              contributes a single bottleneck draw however many sites it has.
#
# Report all three. "none" and "pair" are the bounds, and the gap between them
# is the cost of not knowing the haplotype structure.
assign_clones <- function(dat, method = c("none", "cluster", "pair"), gap = 0.05) {
  method <- match.arg(method)
  dat$clone <- switch(method,
    none    = seq_len(nrow(dat)),
    pair    = match(dat$pair, unique(dat$pair)),
    cluster = {
      id <- integer(nrow(dat)); offset <- 0L
      for (p in unique(dat$pair)) {
        i <- which(dat$pair == p)
        o <- i[order(dat$nu_D[i])]
        # a gap larger than `gap` between consecutive sorted frequencies starts
        # a new block; everything within `gap` of its neighbour joins the run
        brk <- c(TRUE, diff(dat$nu_D[o]) > gap)
        id[o] <- offset + cumsum(brk)
        offset <- max(id)
      }
      id
    })
  dat
}

# Blocks per pair, for reporting how far the effective sample size collapses.
n_blocks <- function(dat) length(unique(dat$clone))


# nb_grid_default in estimate.R stops at 200, and that bound was binding: four
# pairs sat on it in the site-wise fit. It is not a property of the estimator,
# just a grid that was chosen before the near-fixed sites were understood.
#
# This extends the same spacing philosophy rather than going dense: fine where
# Nb is resolvable, coarse where it is not. 72 points to 1000 against 50 to 200,
# which costs about 4.6s per fit instead of 1.0s. A dense 1:1000 grid gives the
# same answers and takes 155s, so it is not worth it.
nb_grid_wide <- c(1:25, seq(30, 100, by = 5), seq(110, 200, by = 10),
                  seq(220, 400, by = 20), seq(450, 1000, by = 50))

# Beta-binomial estimator from code/simulation/R/estimate.R.
#
# `blocks` picks the linkage assumption, see assign_clones(). Anything other
# than "none" polarises first, so that a block's frequency means something.
#
# `ll_margin` sets the identifiability test: a pair is reported as unbounded
# unless its profile log-likelihood drops by at least this much before the grid
# ends. Unbounded pairs are counted in n_pairs_unbounded and kept out of
# nb_pair_median / _min / _max, because an unbounded pair has no upper estimate
# to average. They remain in nb_pair so a per-pair table can show them.
#
# `boot` adds the pair-level bootstrap interval from boot_ci(). Use it. The
# profile interval reported in nb_lo/nb_hi conditions on every pair sharing one
# bottleneck size and reflects only within-model noise, so on this data it
# collapses to a single grid point. The bootstrap resamples pairs, which is the
# unit that actually replicates.
nb_fit_bb <- function(sites, T = 0.01, min_donor_af = DONOR_AF_WINDOW[1],
                      max_donor_af = DONOR_AF_WINDOW[2],
                      min_depth = 20, exclude_pe_ppe = TRUE,
                      require_donor_call = TRUE, nb_grid = nb_grid_wide,
                      blocks = c("none", "cluster", "pair"), gap = 0.05,
                      boot = FALSE, B = 2000, level = 0.95, ll_margin = 1.92) {
  blocks <- match.arg(blocks)
  if (!exists("fit_bb")) {
    stop("source code/simulation/R/estimate.R first (fit_bb / summarise_fit)")
  }
  empty <- list(n_sites = 0L, n_pairs = 0L, n_blocks = 0L, blocks = blocks,
                nb = NA_real_, nb_lo = NA_real_, nb_hi = NA_real_,
                boot_lo = NA_real_, boot_hi = NA_real_,
                nb_pair_median = NA_real_, nb_pair_min = NA_real_,
                nb_pair_max = NA_real_, n_pairs_unbounded = NA_integer_,
                nb_unbounded = NA, nb_pair = numeric(0))

  # polarize_sites() folds every donor frequency above 0.5 down to 1 - af, and
  # as_bb_input() then tests the folded value, so any max_donor_af >= 0.5 is a
  # no-op here. The grid in results/filter_grid shows it directly: windows of
  # 0.50, 0.75, 0.95, 0.99 and 1.00 give identical site counts and identical Nb
  # in all 16 blocked slices, while the same windows move the site-wise
  # estimate from 70 to 19.
  #
  # This is left standing rather than "fixed", because the folded behaviour is
  # the defensible one. Which allele is ref and which is alt is fixed by H37Rv
  # and says nothing about within-host dynamics, so a donor at 0.80 and a donor
  # at 0.20 are the same observation with the labels swapped; thresholding the
  # raw value keeps one and drops the other. What max_donor_af is for is
  # excluding near-monomorphic sites, and once frequencies are folded that job
  # belongs to min_donor_af. The warning is here so the inertness is loud
  # rather than silent: a caller who asks for 0.50 and is given 0.95 should be
  # told, not left to infer it from two identical rows of a sweep.
  if (blocks != "none") {
    if (max_donor_af < 1 && max_donor_af >= 0.5) {
      warning(sprintf(
        "max_donor_af = %g has no effect when blocks = \"%s\": polarisation folds donor frequencies to <= 0.5 first, so min_donor_af = %g is the operative bound",
        max_donor_af, blocks, min_donor_af), call. = FALSE)
    }
    sites <- polarize_sites(sites, verbose = FALSE)
  }
  dat <- as_bb_input(sites, min_donor_af = min_donor_af, max_donor_af = max_donor_af,
                     T = T, min_depth = min_depth, exclude_pe_ppe = exclude_pe_ppe,
                     require_donor_call = require_donor_call)
  if (!nrow(dat)) return(empty)
  dat <- assign_clones(dat, method = blocks, gap = gap)

  args <- list(dat = dat, T = T, blocks = blocks != "none")
  if (!is.null(nb_grid)) args$nb_grid <- nb_grid
  f <- do.call(fit_bb, args)
  r <- summarise_fit(f)

  # A pair with no informative sites gets an all-equal log-likelihood row, and
  # which.max would read that as Nb = 1. Report NA instead.
  nb_pair <- apply(f$ll, 1, function(x) {
    if (all(is.na(x)) || isTRUE(all.equal(min(x), max(x)))) NA_real_
    else f$nb_grid[which.max(x)]
  })
  ci <- if (boot) boot_ci(f, B = B, level = level) else c(lo = NA_real_, hi = NA_real_)

  # Identifiability, tested on the profile likelihood rather than on where the
  # argmax happens to land. A pair bounds Nb from above only if its profile
  # log-likelihood has fallen by ll_margin before the grid ends; 1.92 is the
  # 95% chi-square cutoff on one parameter, so a smaller drop means the last
  # grid point is still inside the interval and arbitrarily large Nb is not
  # excluded.
  #
  # Testing argmax == last grid point, which is what this did first, is far too
  # weak. In the cluster-blocked fit on unfiltered sites it flags 3 pairs while
  # 13 are actually unbounded, because a likelihood can peak at a low Nb and
  # then never fall away: COL_004 peaks at 23 and COL_024 at 9, yet neither
  # excludes Nb = 1000. Those are identifiability failures that an argmax test
  # cannot see.
  gap_end   <- apply(f$ll, 1, function(x)
                 if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE) - x[length(x)])
  unbounded <- !is.na(nb_pair) & !is.na(gap_end) & gap_end < ll_margin
  ident     <- !is.na(nb_pair) & !unbounded

  pooled_ll  <- colSums(f$ll, na.rm = TRUE)
  nb_unbound <- (max(pooled_ll) - pooled_ll[length(pooled_ll)]) < ll_margin

  list(n_sites            = nrow(dat),
       n_pairs            = length(unique(dat$pair)),
       n_blocks           = n_blocks(dat),
       blocks             = blocks,
       nb                 = r$nb_hat,
       nb_lo              = r$nb_lower,
       nb_hi              = r$nb_upper,
       boot_lo            = unname(ci[["lo"]]),
       boot_hi            = unname(ci[["hi"]]),
       nb_pair_median     = if (any(ident)) median(nb_pair[ident]) else NA_real_,
       nb_pair_min        = if (any(ident)) min(nb_pair[ident])    else NA_real_,
       nb_pair_max        = if (any(ident)) max(nb_pair[ident])    else NA_real_,
       n_pairs_unbounded  = sum(unbounded),
       nb_unbounded       = isTRUE(unname(nb_unbound)),
       nb_pair            = nb_pair)
}

# ViralBottleneck package, pooled run. Reported fields match nb_fit_bb where
# they exist; the per-pair fields need pooled = FALSE and are left NA.
nb_viralbottleneck <- function(sites, variant_calling = 0.05, method = "Beta_binomial_Exact",
                               min_depth = 20, Nbmax = 1000,
                               boot = FALSE, B = NULL, blocks = NULL, gap = NULL, ...) {
  res <- run_viralbottleneck(sites, method = method, variant_calling = variant_calling,
                             donor_depth_threshold = min_depth,
                             recipient_depth_threshold = min_depth,
                             Nbmax = Nbmax, pooled = TRUE, ...)
  p <- res[res$pair_id == "pooled", ]
  list(n_sites = if (!is.null(res$n_sites_used)) res$n_sites_used[1] else NA_integer_,
       n_pairs = length(unique(sites$pair_id)), n_blocks = NA_integer_, blocks = "none",
       nb = p$transmission_bottleneck_size[1], nb_lo = p$CI_low[1], nb_hi = p$CI_high[1],
       boot_lo = NA_real_, boot_hi = NA_real_,
       nb_pair_median = NA_real_, nb_pair_min = NA_real_, nb_pair_max = NA_real_,
       n_pairs_unbounded = NA_integer_,
       nb_unbounded = isTRUE(p$transmission_bottleneck_size[1] >= Nbmax),
       nb_pair = numeric(0))
}

# Configuration names carry a line break so they wrap on a figure axis. That
# break must never reach a TSV: an unquoted newline inside a field splits the
# row and the file no longer reads back. Flatten before writing, always.
flatten_config <- function(d) {
  if (!is.null(d$config)) d$config <- gsub("[\r\n]+", " ", d$config)
  d
}

# Writes the comparison to out_dir: the per-config table, the per-pair
# estimates, and the mask actually used, so a run can be reproduced and the BED
# promoted to assets/ once it is settled.
write_qc_comparison <- function(sites, configs, out_dir, mask_bed = NULL,
                                estimator = nb_fit_bb, ...) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  cmp <- compare_qc(sites, configs, estimator = estimator, ...)
  pp  <- compare_qc_per_pair(sites, configs, estimator = estimator, ...)
  write.table(flatten_config(cmp), file.path(out_dir, "qc_comparison.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(flatten_config(pp), file.path(out_dir, "qc_comparison_per_pair.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  if (!is.null(mask_bed) && !is.character(mask_bed)) {
    write_mask_bed(mask_bed[, c("chrom", "start", "end")],
                   file.path(out_dir, "qc_mask.bed"))
  }
  message("wrote comparison to ", out_dir)
  list(comparison = cmp, per_pair = pp)
}


# The five configurations worth looking at: nothing, each exclusion alone, both,
# and the count-based rule in place of the region mask.
qc_config_default <- function(mask_bed, exclude_pairs = "COL_006",
                              recurrent_min_pairs = 5) {
  list(
    # PE/PPE mask only, every pair kept. mask_bed = NULL and declust_bp = 0 are
    # explicit: these configurations must not inherit the shipped masks or the
    # de-clustering default, or the baseline row would already carry filters the
    # others are being compared against.
    "No exclusions" = list(mask_bed = NULL, declust_bp = 0),
    # drop sites inside the artifact-hotspot regions, keep every pair
    "Region mask" = list(mask_bed = mask_bed, declust_bp = 0),
    # drop the mixed-infection pair outright, mask no extra regions
    "Drop mixed pair" = list(mask_bed = NULL, declust_bp = 0,
                             exclude_pairs = exclude_pairs),
    # both: the configuration I would report
    "Region mask\n+ drop pair" = list(mask_bed = mask_bed, declust_bp = 0,
                                            exclude_pairs = exclude_pairs),
    # the count-based rule in place of the region mask, for comparison
    "Recurrence rule\n+ drop pair" = list(mask_bed = NULL, declust_bp = 0,
                                                drop_recurrent = TRUE,
                                                recurrent_min_pairs = recurrent_min_pairs,
                                                exclude_pairs = exclude_pairs)
  )
}

# One line of prose per configuration, for a figure caption or a methods note.
qc_config_legend <- function(recurrent_min_pairs = 5, exclude_pairs = "COL_006") {
  c(sprintf("Region mask: sites inside the recurrent-position hotspot regions are dropped. Recurrence rule: any position polymorphic in >= %d pairs is dropped.", recurrent_min_pairs),
    sprintf("Drop mixed pair: %s is removed entirely, as a two-strain infection that breaks the single-source assumption.", paste(exclude_pairs, collapse = ", ")),
    "All configurations keep the PE/PPE mask, depth >= 20 in both hosts, and a donor-called variant.",
    "Fitted site-wise, which assumes free recombination. Mtb is clonal: see the linkage figure for the estimate that accounts for it.")
}

# Each configuration re-fitted across variant-calling thresholds. The threshold
# sets both the donor polymorphism window and the recipient censoring point, and
# is passed to the recurrence rule too, so a configuration means the same thing
# at every threshold.
compare_qc_threshold <- function(sites, configs,
                                 thresholds = c(0.01, 0.02, 0.05, 0.10),
                                 estimator = nb_fit_bb,
                                 af_range = DONOR_AF_WINDOW, ...) {
  grid <- expand.grid(config = names(configs), threshold = thresholds,
                      stringsAsFactors = FALSE)
  rows <- Map(function(nm, thr) {
    a <- configs[[nm]]
    a$verbose  <- FALSE
    # The donor window stays fixed. Deriving it from thr swept two things at
    # once: at thr = 0.01 the window reopened to 0.01-0.99, readmitting the
    # near-fixed sites DONOR_AF_WINDOW exists to exclude, so the trend read as
    # a threshold effect when it was really the window widening.
    a$af_range <- af_range
    s <- do.call(qc_sites, c(list(sites), a))
    message(sprintf("compare_qc_threshold: %s at %.2f", gsub("\n", " ", nm), thr))
    # Estimators name the threshold differently (nb_fit_bb takes T,
    # run_viralbottleneck takes variant_calling) and reject arguments they do
    # not declare, so pass only what this estimator actually has.
    fm   <- names(formals(estimator))
    args <- list(s)
    if ("T"               %in% fm) args$T               <- thr
    if ("variant_calling" %in% fm) args$variant_calling <- thr
    if ("min_donor_af"    %in% fm) args$min_donor_af    <- af_range[1]
    if ("max_donor_af"    %in% fm) args$max_donor_af    <- af_range[2]
    r <- do.call(estimator, c(args, list(...)))
    data.frame(config = nm, threshold = thr,
               r[setdiff(names(r), "nb_pair")], stringsAsFactors = FALSE)
  }, grid$config, grid$threshold)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Same configuration repeated over recurrence thresholds, to show whether the
# count-based rule is threshold-sensitive here.
qc_config_recurrent_sweep <- function(ks = c(2, 3, 5, 7, 10, 13),
                                      exclude_pairs = "COL_006") {
  setNames(lapply(ks, function(k)
    list(drop_recurrent = TRUE, recurrent_min_pairs = k, exclude_pairs = exclude_pairs)),
    sprintf("%d", ks))
}
