# ------------------------------------------------------------------------------
# test_provenance.R
#
# bb_pair_summary.tsv records the settings a results/ directory was produced
# under. These check that read_bb_sites() picks them up and that a cutoff below
# the pipeline's pre-filter is refused rather than silently analysed.
#
# Run from R/:  Rscript test_provenance.R
# ------------------------------------------------------------------------------
source("as_bb_input.R")
source("calibrate_floor.R")

n_fail <- 0
ok <- function(label, cond) {
  if (isTRUE(cond)) cat("ok   ", label, "\n") else { cat("FAIL ", label, "\n"); n_fail <<- n_fail + 1 }
}
errs <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
warns <- function(expr) {
  w <- FALSE
  withCallingHandlers(expr, warning = function(c) { w <<- TRUE; invokeRestart("muffleWarning") })
  w
}

dir <- file.path(tempdir(), "prov"); dir.create(dir, showWarnings = FALSE)
sites <- data.frame(
  pair_id = "P1", chrom = "c", pos = c(100, 200), ref = "A", alt = "G",
  donor_depth = 400L, donor_alt = c(60L, 40L), donor_af = c(0.15, 0.10),
  recipient_depth = 300L, recipient_alt = c(2L, 30L),
  recipient_af = c(0.0067, 0.10),
  mask_pe_ppe = FALSE, called_in_donor = TRUE, called_in_recipient = c(FALSE, TRUE),
  donor_prefilter = TRUE, recipient_prefilter = TRUE, stringsAsFactors = FALSE)
write.table(sites, file.path(dir, "bb_sites.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

summ <- data.frame(pair_id = "P1", n_sites = 2L,
                   mask_file = "H37Rv_ppe.bed.gz", mask_md5 = "abc123", mask_regions = 170L,
                   prefilter_min_alt = 3, prefilter_min_af = 0.005,
                   min_mapq = 30L, min_baseq = 20L, stringsAsFactors = FALSE)
write.table(summ, file.path(dir, "bb_pair_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

s <- read_bb_sites(file.path(dir, "bb_sites.tsv"))
p <- bb_provenance(s)
ok("provenance is picked up from the sibling summary", !is.null(p))
ok("mask file recorded",      identical(p$mask_file, "H37Rv_ppe.bed.gz"))
ok("mask md5 recorded",       identical(p$mask_md5, "abc123"))
ok("pre-filter af recorded",  identical(as.numeric(p$prefilter_min_af), 0.005))
ok("read filters recorded",   as.numeric(p$min_mapq) == 30 && as.numeric(p$min_baseq) == 20)

ok("T below the pre-filter is refused",      errs(as_bb_input(s, T = 0.002)))
ok("T at the pre-filter is allowed",         !errs(as_bb_input(s, T = 0.005)))
ok("T above the pre-filter is allowed",      !errs(as_bb_input(s, T = 0.02)))
ok("the override downgrades it to a warning",
   warns(as_bb_input(s, T = 0.002, allow_below_prefilter = TRUE)))
ok("censor = floor does not hit the flat-T guard",
   !errs(as_bb_input(call_sites(s, 0.02), censor = "floor")))

# a table written before provenance existed: warn, do not block
bare <- read_bb_sites(file.path(dir, "bb_sites.tsv"),
                      summary_path = file.path(dir, "nope.tsv"))
ok("no summary means no provenance", is.null(bb_provenance(bare)))
ok("unrecorded pre-filter does not block",  !errs(as_bb_input(bare, T = 0.002)))
ok("and does not warn on every call",       !warns(as_bb_input(bare, T = 0.002)))

# a real results directory from before provenance existed: say so once, at read
old <- data.frame(pair_id = "P1", n_sites = 2L, stringsAsFactors = FALSE)
write.table(old, file.path(dir, "old.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ok("a summary without run settings warns at read time",
   warns(read_bb_sites(file.path(dir, "bb_sites.tsv"),
                       summary_path = file.path(dir, "old.tsv"))))

# pairs counted under different settings must not be pooled
mixed <- rbind(summ, transform(summ, pair_id = "P2", prefilter_min_af = 0.01))
write.table(mixed, file.path(dir, "mixed.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ok("mixed settings across pairs are refused",
   errs(read_bb_sites(file.path(dir, "bb_sites.tsv"),
                      summary_path = file.path(dir, "mixed.tsv"))))

# call_sites takes its clamp from the table instead of the hard-coded 3
summ8 <- transform(summ, prefilter_min_alt = 8)
write.table(summ8, file.path(dir, "alt8.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
s8 <- read_bb_sites(file.path(dir, "bb_sites.tsv"), summary_path = file.path(dir, "alt8.tsv"))
ok("call_sites clamps to the recorded pre-filter",
   all(call_sites(s8, 0.001, allow_below_prefilter = TRUE)$donor_k_min == 8))
ok("call_sites falls back to 3 without provenance",
   all(call_sites(bare, 0.001, allow_below_prefilter = TRUE)$donor_k_min == 3))

cat(sprintf("\n%d passed, %d failed\n", 17 - n_fail, n_fail))
if (n_fail) quit(status = 1)
