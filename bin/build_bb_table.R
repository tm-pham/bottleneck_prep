#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# build_bb_table.R
#
# Combines the per-pair outputs of COUNT_PAIR into:
#   bb_sites.tsv        one row per pair x site x alt allele
#   bb_pair_summary.tsv one row per pair
#   minor_hist.tsv      per sample: unmasked positions by depth x minor-allele
#                       count, the input to R/calibrate_floor.R
#
# Reads from the working directory: <pair>.counts.tsv, <pair>.minor_hist.tsv
#
# No variant calling happens here. A row is written for every alt allele that
# passes the pre-filter (>= min_alt reads and >= min_af of depth) in either
# host at a candidate position, so the table is a superset of anything the
# R-side floor can call. Which rows count as variants is decided by
# call_sites() in R/calibrate_floor.R. Base R only.
# ------------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) {
    if (!is.null(default)) return(default)
    stop("missing argument ", flag)
  }
  args[i + 1]
}
pairs_path  <- get_arg("--pairs")
mask_path   <- get_arg("--mask")
min_alt     <- as.numeric(get_arg("--min-alt"))
min_af      <- as.numeric(get_arg("--min-af"))
# Provenance only: recorded in bb_pair_summary.tsv so a results/ directory says
# which settings produced it. Optional, so direct callers need not pass them.
min_mapq    <- get_arg("--min-mapq",  NA_character_)
min_baseq   <- get_arg("--min-baseq", NA_character_)
out_sites   <- get_arg("--out-sites")
out_summary <- get_arg("--out-summary")
out_hist    <- get_arg("--out-hist")

read_all <- function(pattern) {
  files <- list.files(".", pattern = pattern, full.names = TRUE)
  files <- files[file.info(files)$size > 0]
  if (!length(files)) return(NULL)
  do.call(rbind, lapply(files, read.delim, sep = "\t", quote = "",
                        colClasses = "character", comment.char = ""))
}

counts <- read_all("\\.counts\\.tsv$")
hist   <- read_all("\\.minor_hist\\.tsv$")
pairs  <- read.delim(pairs_path, sep = "\t", colClasses = "character", check.names = FALSE)
if (is.null(counts)) stop("no <pair>.counts.tsv files found")
if (is.null(hist))   stop("no <pair>.minor_hist.tsv files found")

# ---- one row per (position, alt allele) ----
alts  <- strsplit(counts$alts, ",", fixed = TRUE)
n_alt <- lengths(alts)
row   <- rep(seq_len(nrow(counts)), n_alt)       # which position
idx   <- sequence(n_alt)                         # which alt at that position (1-based)

# AD-style fields ("ref,alt1,alt2,...") as integer vectors of length 1 + n_alt.
# Anything malformed or missing (".") becomes all zeros, so the indexing below
# can never read into the neighbouring position's values.
ad_list <- function(x) {
  v <- lapply(strsplit(x, ",", fixed = TRUE), function(s) {
    s <- suppressWarnings(as.integer(s)); s[is.na(s)] <- 0L; s
  })
  bad <- lengths(v) != n_alt + 1L
  v[bad] <- lapply(n_alt[bad] + 1L, integer)
  v
}
# Element i of v[[row]], for each expanded row, without a per-row loop.
pick <- function(v, i) {
  off <- c(0, cumsum(as.numeric(lengths(v))))[row]
  unlist(v, use.names = FALSE)[off + i]
}

host_counts <- function(role) {
  AD  <- ad_list(counts[[paste0(role, "_AD")]])
  ADF <- ad_list(counts[[paste0(role, "_ADF")]])
  ADR <- ad_list(counts[[paste0(role, "_ADR")]])
  depth <- vapply(AD, sum, numeric(1))[row]
  alt_n <- pick(AD, idx + 1L)
  out <- data.frame(ref_n   = pick(AD, 1L),
                    alt_n   = alt_n,
                    depth   = depth,
                    af      = ifelse(depth > 0, alt_n / depth, NA_real_),
                    # Element 1 of ADF/ADR is the reference allele's forward and
                    # reverse count. Carried through so a strand-bias test can
                    # use the full 2x2 table (ref/alt x forward/reverse) rather
                    # than the alt column alone: a Fisher p-value needs both
                    # rows, and bcftools already reports them per allele. The
                    # test itself stays in R, where it can be changed without
                    # re-counting.
                    ref_fwd = pick(ADF, 1L),
                    ref_rev = pick(ADR, 1L),
                    alt_fwd = pick(ADF, idx + 1L),
                    alt_rev = pick(ADR, idx + 1L))
  setNames(out, paste0(role, c("_ref", "_alt", "_depth", "_af",
                               "_ref_fwd", "_ref_rev", "_alt_fwd", "_alt_rev")))
}

sites <- data.frame(pair_id = counts$pair_id[row], chrom = counts$chrom[row],
                    pos = as.integer(counts$pos[row]), ref = counts$ref[row],
                    alt = unlist(alts, use.names = FALSE), stringsAsFactors = FALSE)
sites <- cbind(sites, host_counts("donor"), host_counts("recipient"))

# Keep real bases only (drops mpileup's <*> placeholder) and alleles that pass
# the pre-filter in at least one host. At a fixed difference with the reference
# surviving as the minor allele, the alt is the major allele and passes, so the
# site is kept with donor_af near 1, as polarisation in R expects.
passes <- function(k, n) n > 0 & k >= min_alt & k >= min_af * n
sites$donor_prefilter     <- passes(sites$donor_alt, sites$donor_depth)
sites$recipient_prefilter <- passes(sites$recipient_alt, sites$recipient_depth)
sites <- sites[sites$alt %in% c("A", "C", "G", "T") &
               (sites$donor_prefilter | sites$recipient_prefilter), ]

# ---- PE/PPE (and anything else in the mask BED): flag, do not drop ----
# BED intervals are (start, end]. Merged per chromosome first, so findInterval
# on the starts finds the only interval that can contain a position.
# Drop comment, track and browser lines, exactly as bin/scan_pileup.sh does.
# The two readers must agree: read as data, a track line becomes a region with
# no coordinates and adds one to the mask_regions recorded in the summary.
mask_lines <- readLines(gzfile(mask_path), warn = FALSE)
mask_lines <- mask_lines[!grepl("^(#|track|browser)", mask_lines)]
if (!length(mask_lines)) stop("mask BED has no regions: ", mask_path)
bed <- read.delim(text = paste(mask_lines, collapse = "\n"), header = FALSE,
                  stringsAsFactors = FALSE)
bed <- data.frame(chrom = bed[[1]], start = as.numeric(bed[[2]]), end = as.numeric(bed[[3]]))
if (anyNA(bed$start) || anyNA(bed$end))
  stop("mask BED has rows without numeric start/end: ", mask_path)
in_mask <- function(chrom, pos) {
  out <- logical(length(pos))
  for (ch in intersect(unique(chrom), bed$chrom)) {
    b <- bed[bed$chrom == ch, ]
    b <- b[order(b$start), ]
    s <- b$start[1]; e <- b$end[1]; S <- numeric(0); E <- numeric(0)
    for (j in seq_len(nrow(b))[-1]) {
      if (b$start[j] <= e) e <- max(e, b$end[j])
      else { S <- c(S, s); E <- c(E, e); s <- b$start[j]; e <- b$end[j] }
    }
    S <- c(S, s); E <- c(E, e)
    w <- chrom == ch
    i <- findInterval(pos[w], S, left.open = TRUE)      # number of starts < pos
    out[w] <- i > 0 & pos[w] <= E[pmax(i, 1)]
  }
  out
}
sites$mask_pe_ppe <- in_mask(sites$chrom, sites$pos)

# ---- run provenance, carried into bb_pair_summary.tsv ------------------------
# Which mask and which thresholds produced this table. Without these, a results/
# directory counted under one setting is indistinguishable from another, and the
# R side cannot check that its cutoffs sit at or above the pipeline's pre-filter.
# The md5 catches a mask file edited in place under the same name.
mask_name    <- basename(mask_path)
mask_md5     <- unname(tools::md5sum(mask_path))
mask_regions <- nrow(bed)

# ---- join pair metadata (donor/recipient ids, cohort, anything else supplied) ----
sites <- merge(pairs, sites, by = "pair_id", all.y = TRUE, sort = FALSE)
sites <- sites[order(sites$pair_id, sites$chrom, sites$pos, sites$alt), ]
write.table(sites, out_sites, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# ---- minor-allele-depth distribution, one copy per sample ----
# A sample in several pairs is scanned once per pair with identical results;
# keep the copy from the first pair it appears in.
hist$depth <- as.integer(hist$depth)
hist$minor <- as.integer(hist$minor)
hist$n_positions <- as.numeric(hist$n_positions)
first_pair <- tapply(hist$pair_id, hist$sample_id, min)
hist <- hist[hist$pair_id == first_pair[hist$sample_id], ]
hist <- aggregate(n_positions ~ sample_id + depth + minor, data = hist, FUN = sum)
hist <- hist[order(hist$sample_id, hist$depth, hist$minor), ]
write.table(hist, out_hist, sep = "\t", quote = FALSE, row.names = FALSE)

# ---- per-pair summary (every pair in the manifest appears, even with 0 sites) ----
# Depths are genome-wide over unmasked positions (from the histogram), not
# over candidate sites, so they describe the library rather than the variants.
genome_depth <- function(s) {
  h <- hist[hist$sample_id == s, ]
  if (!nrow(h)) return(c(n = NA, median = NA))
  d <- rowsum(h$n_positions, h$depth)
  dep <- as.numeric(rownames(d)); w <- d[, 1]
  c(n = sum(w), median = dep[which(cumsum(w) >= sum(w) / 2)[1]])
}
summ <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
  p <- pairs$pair_id[i]
  d <- sites[sites$pair_id == p, ]
  gd <- genome_depth(pairs$donor_sample_id[i])
  gr <- genome_depth(pairs$recipient_sample_id[i])
  data.frame(
    pair_id                      = p,
    n_sites                      = nrow(d),
    n_prefilter_donor            = sum(d$donor_prefilter),
    n_prefilter_recipient        = sum(d$recipient_prefilter),
    n_prefilter_both             = sum(d$donor_prefilter & d$recipient_prefilter),
    n_prefilter_donor_unmasked   = sum(d$donor_prefilter & !d$mask_pe_ppe),
    donor_positions_unmasked     = gd[["n"]],
    recipient_positions_unmasked = gr[["n"]],
    median_donor_depth           = gd[["median"]],
    median_recipient_depth       = gr[["median"]],
    # provenance: constant across pairs, repeated so any slice carries it
    mask_file                    = mask_name,
    mask_md5                     = mask_md5,
    mask_regions                 = mask_regions,
    prefilter_min_alt            = min_alt,
    prefilter_min_af             = min_af,
    min_mapq                     = min_mapq,
    min_baseq                    = min_baseq
  )
}))
write.table(summ, out_summary, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

message(sprintf("bb_sites.tsv: %d rows across %d pairs; minor_hist.tsv: %d samples",
                nrow(sites), length(unique(sites$pair_id)), length(unique(hist$sample_id))))
