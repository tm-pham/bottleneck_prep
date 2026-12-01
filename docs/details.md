# bottleneck_prep

A small Nextflow pipeline that turns **mtb-call2 BAMs** and a **hand-verified donor–recipient pair list** into one table of allele counts per pair × site, plus a per-sample error histogram. Together they are the input to the beta-binomial estimator in `code/simulation/R/estimate.R`.

Per-sample processing (trimming, Kraken2, mapping) stays in [ksw9/mtb-call2](https://github.com/ksw9/mtb-call2). This pipeline only does the per-pair step that mtb-call2 doesn't cover. **No variant caller is used.** Earlier versions took candidate sites from LoFreq. Now variants are called in R from the read counts, with a flat frequency threshold by default or, optionally, a floor calibrated on each sample's own error rate.

```
FASTQ ──mtb-call2──► BAM (per sample)
                                │
            pairs.tsv ──────────┤
                                ▼
                      bottleneck_prep (this)
          COUNT_PAIR (per pair)  →  BUILD_BB_TABLE
                                ▼
       bb_sites.tsv, error_hist.tsv, bb_pair_summary.tsv
                                ▼
   R/calibrate_floor.R  →  call_sites()  →  R/as_bb_input.R  →  estimate.R::fit_bb()
```

## What it does

For each pair:

1. **Counts alleles at every covered position in both BAMs** with one `bcftools mpileup` over the whole genome (MAPQ ≥ 20, BQ ≥ 20, no BAQ, no depth cap).
2. **Keeps candidate positions:** those where the *minor* allele (the second most common base) has at least `prefilter_min_alt` reads (default 3) and at least `prefilter_min_af` of the depth (default 0.5%), in the donor *or* the recipient. This is a permissive pre-filter, not a variant call. A donor iSNV missing from the recipient is kept, with `k = 0` at the recipient's real depth. For the beta-binomial, those lost variants are the informative sites.
3. **Tabulates the error histogram.** For each host, it counts how many positions outside the mask have depth *d* and minor-allele count *k*. Nearly every position is truly monomorphic, so this is the sample's error distribution.
4. **Flags, doesn't drop,** sites in the PE/PPE mask (`assets/H37Rv_ppe.bed.gz`, the same BED as mtb-call2).

No calling floor, frequency threshold, depth filter or mask is applied in the pipeline. They are all arguments in R, so they can be changed without re-running Nextflow.

## Step 0: settings to change in mtb-call2

mtb-call2 doesn't publish BAMs by default. In `mtb-call2/main.nf`, uncomment the two `bam_files` lines: one in `publish:` and one in the `output {}` block (`slurm/patch_mtbcall2.py` does this). Set `run_lofreq = false` (`slurm/03_mtbcall2.slr` passes `--run_lofreq false`). Its output is no longer used.

## Inputs

**samplesheet.tsv**, one row per sample. `bai` is optional and defaults to `<bam>.bai`. Extra columns (e.g. an old `lofreq_vcf`) are ignored.

| sample_id | bam |
|---|---|
| S1 | /path/S1_filtered.bam |

To generate it from an mtb-call2 results folder: `bin/make_samplesheet.sh /path/to/mtb-call2/results > samplesheet.tsv`

**pairs.tsv**, one row per pair, curated by hand *before* looking at sequence data. It needs `pair_id`, `donor_sample_id` and `recipient_sample_id`; any extra columns (cohort, dates, link type, …) are carried into the output. See `assets/pairs_template.tsv`.

**reference**: the H37Rv FASTA used by mtb-call2, with its `.fai`.

## Running

```bash
# on CHPC (SLURM + Apptainer; reuses the mtb-call2 variantcalling image)
module load nextflow apptainer
nextflow run main.nf -profile chpc \
  --samplesheet samplesheet.tsv \
  --pairs pairs.tsv \
  --reference /path/to/mtb-call2/resources/refs/H37Rv.fasta \
  --outdir results/colangeli

# built-in synthetic test (needs bwa, samtools, bgzip, bcftools, Rscript on PATH)
python3 tests/make_test_data.py
nextflow run main.nf -profile test
```

COUNT_PAIR now piles up the whole genome (4.4 Mb, two BAMs at a few hundred x) instead of a few thousand sites, so it takes much longer than before. Its time limit is 8 h, the notchpeak-shared-short cap.

## Outputs

- `bb_sites.tsv`: one row per pair × candidate site × alt allele. It contains:
  - the pair metadata;
  - re-counted `*_ref`, `*_alt`, `*_depth` and `*_af` for each host;
  - strand-split alt counts (`*_alt_fwd`, `*_alt_rev`);
  - `donor_prefilter` / `recipient_prefilter`: whether the allele passed the pre-filter in that host;
  - `mask_pe_ppe`.

  It has **no `called_in_*` columns**. `call_sites()` adds them.
- `error_hist.tsv`: `sample_id, depth, minor, n_positions` over unmasked positions, one copy per sample.
- `bb_pair_summary.tsv`: per pair, candidate sites (total, by host, both, donor outside the mask), unmasked positions covered, and genome-wide median depth per host. Check this first.
- `pairs/<pair_id>/`: the per-pair candidate counts and error histograms, kept for debugging.

## Calling variants: flat threshold (default) or calibrated floor

The same question comes up twice: is a donor variant real, and is a donor variant still detectable in the recipient? Both need a cutoff below which a few reads could be sequencing error. There are two ways to set it. Both give a different cutoff *in reads* at every site, because depth differs between sites. They differ in what stays fixed.

**Flat threshold (default).** One frequency T for every site, as in Sobel Leonard et al. The cutoff in reads is `ceiling(T × depth)`. It is simple and standard, but the false-call rate it implies changes with depth: a T that is safe at 100× is stricter than necessary at 1000×. Choose T together with `min_depth`, and use `calibrate_floor()` to check that T is above the error floor at the depths you keep.

**Calibrated floor (option).** You fix a false-positive budget instead (`fp_per_sample`, default 1 expected false call per sample genome-wide), and `calibrate_floor()` works out the cutoff at each depth:

1. It fits a beta-binomial (error rate and between-position overdispersion) to the minor-allele counts in `error_hist.tsv`, per sample and per depth band (8 bands with equal numbers of positions). The fit is truncated at 2% (at least 4 reads), so real iSNVs and fixed differences don't inflate it.
2. The per-position false-call probability is `fp_per_sample / unmasked positions` (about 2.4 × 10⁻⁷ for a budget of 1).
3. At each depth n, `k_min(n)` is the smallest count whose tail probability under the fitted model is at or below that. It is never below `min_alt` (3) reads or `min_af` (0.5%), which match the pipeline's pre-filter.

`error_fit_check()` compares the observed and fitted numbers of positions with 0, 1, 2, … minor reads. Below the floor they should agree, and that agreement is what the tail extrapolation rests on.

In both cases a site is **called** in a host when the allele has at least *k_min* reads and the remaining reads also number at least *k_min*, so the host is polymorphic there. A fixed difference is not a call.

## Into the estimator

```r
source("code/simulation/R/estimate.R")
source("code/bottleneck_prep/R/as_bb_input.R")
source("code/bottleneck_prep/R/calibrate_floor.R")
sites <- read_bb_sites("code/bottleneck_prep/results/colangeli/bb_sites.tsv")

# default: flat threshold on both sides
sites <- call_sites(sites, 0.02)                  # donor calls at >= 2%
dat   <- as_bb_input(sites, T = 0.02, min_depth = 20,
                     min_donor_af = 0.02, max_donor_af = 0.98,
                     exclude_pe_ppe = TRUE)
bb_site_counts(dat)          # sites per pair after filtering
fit   <- fit_bb(dat, T = 0.02)                    # use the SAME T in both calls
summarise_fit(fit)

# option: calibrated floor on both sides
fl    <- calibrate_floor(read_error_hist("code/bottleneck_prep/results/colangeli/error_hist.tsv"))
sites <- call_sites(sites, fl)
dat   <- as_bb_input(sites, censor = "floor", min_depth = 20)
fit   <- fit_bb(dat)                              # reads the per-site limit from dat$k_min_R
```

`as_bb_input()` does the following:

- keeps donor-called sites only (the Sobel Leonard definition);
- requires `min_depth` in **both** hosts, dropping failing sites rather than recording them as zero;
- records a recipient count below the cutoff as 0 ("not detected"): below T with `censor = "flat"`, below `recipient_k_min` with `censor = "floor"`. In floor mode the per-site cutoff is written out as `k_min_R`;
- uses the re-counted donor frequency as `nu_D`.

`fit_bb()` accounts for that zeroing (the threshold correction): a site recorded as 0 means "fewer reads than the cutoff", not "no reads". It uses T, or the `k_min_R` column when present, and refuses input where the data were zeroed with a different cutoff than it was told. With T, results are identical to the earlier code.

In simulations with overdispersed error (`R/test_threshold_modes.R`, and a 20-replicate comparison at depths 50–1000× and 20–150×), flat 1%, flat 3% and the calibrated floor for the recipient gave nearly the same Nb (median 5 for truth 5; 20–22 for truth 20), as long as the estimator was told the same cutoff the data were zeroed with. Donor calling was not varied in those simulations.

## Known simplifications

- SNPs only (`mpileup -I`).
- The PE/PPE mask is the only mask applied in the pipeline. The recurrence mask and others live in `R/qc_filters.R`.
- The error model is fitted per sample and depth stratum, not per sequence context or position. Systematic, position-specific artefacts are left to the recurrence mask and strand filter.
- No mixed-infection or contamination screen at the pair level. Use mtb-call2's Kraken2 and TB-Profiler outputs to exclude samples before building `pairs.tsv`.
- Output is TSV, not Parquet.
