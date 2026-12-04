# bottleneck_prep

A small Nextflow pipeline that turns **mtb-call2 BAMs** and a **hand-verified donor–recipient pair list** into one table of allele counts per pair × site, plus a per-sample minor-allele-depth distribution. Together they are the input to the beta-binomial estimator in `code/simulation/R/estimate.R`.

Per-sample processing (trimming, Kraken2, mapping) stays in [ksw9/mtb-call2](https://github.com/ksw9/mtb-call2). This pipeline only does the per-pair step that mtb-call2 doesn't cover. **No variant caller is used.** Earlier versions took candidate sites from LoFreq. Now variants are called in R from the read counts, with a flat frequency threshold by default or, optionally, a floor calibrated on each sample's own error rate.

```
FASTQ ──mtb-call2──► BAM (per sample)
                                │
            pairs.tsv ──────────┤
                                ▼
                      bottleneck_prep (this)
          COUNT_PAIR (per pair)  →  BUILD_BB_TABLE
                                ▼
       bb_sites.tsv, minor_hist.tsv, bb_pair_summary.tsv
                                ▼
   R/calibrate_floor.R  →  call_sites()  →  R/as_bb_input.R  →  estimate.R::fit_bb()
```

## What it does

For each pair:

1. **Counts alleles at every covered position in both BAMs** with one `bcftools mpileup` over the whole genome (MAPQ ≥ 30, BQ ≥ 20, no BAQ, no depth cap; see [Threshold decisions](#threshold-decisions)).
2. **Keeps candidate positions:** those where the *minor* allele (the second most common base) has at least `prefilter_min_alt` reads (default 3) and at least `prefilter_min_af` of the depth (default 0.5%), in the donor *or* the recipient. This is a permissive pre-filter, not a variant call; both numbers are project choices, see [Threshold decisions](#threshold-decisions). A donor iSNV missing from the recipient is kept, with `k = 0` at the recipient's real depth. For the beta-binomial, those lost variants are the informative sites.
3. **Tabulates the minor-allele-depth distribution.** For each host, it counts how many positions outside the mask have depth *d* and minor-allele count *k*. No judgement is made about what those minor reads are: nearly all are error, because nearly every position is truly monomorphic, but real iSNVs are in there too. The error model is fitted from this in R, where the fit is truncated to leave real variants out (`calibrate_floor()`).
4. **Flags, doesn't drop,** sites in the PE/PPE mask (`assets/H37Rv_ppe.bed.gz`, the same BED as mtb-call2).

No calling floor, frequency threshold, depth filter or mask is applied in the pipeline. They are all arguments in R, so they can be changed without re-running Nextflow. Every threshold, in Nextflow and in R, is listed with its source in [Threshold decisions](#threshold-decisions).

## Threshold decisions

Every cutoff in the pipeline, what it is, and where it comes from. "Project choice" means we picked it and no paper backs that particular number; the reason is given instead, with the nearest published values for comparison. Study details are in [Read and base quality filters](#read-and-base-quality-filters) below, and in `literature/_literature_overview.md` in the main project.

**Applied while counting** (`nextflow.config`; changing any of these means re-running `COUNT_PAIR`, a few hours per pair):

| Threshold | Value | Setting | Where it comes from |
|---|---|---|---|
| Mapping quality | ≥ 30 | `min_mapq` | Trauner 2017, Vargas 2021, Martin 2018 and Lee 2020 all use > 30. Marin 2022, the one Mtb benchmark, recommends ≥ 40 (99.1% precision, 85.8% recall). Was 20 until 2026-12-04. |
| Base quality | ≥ 20 | `min_baseq` | Trauner 2017, Séraphin 2019, Colangeli 2020 (MTBseq). The modal value in Mtb work. |
| BAQ | off (`-B`) | hard-coded | MTBseq (`samtools mpileup -B`) and TB-Profiler (`bcftools mpileup -B`) both disable it. Our reason: BAQ drops real low-frequency alt reads and biases allele frequencies downward, which matters for a frequency-based estimator. No Mtb paper discusses it. **Reviewed and kept off on 2026-12-04**, after the point was raised that BAQ also suppresses the false SNPs that misalignment near an indel produces. Both effects are real and pull opposite ways; we keep allele frequencies unbiased and address indel-adjacent artefacts with proximity de-clustering instead (`qc_sites(declust_bp=)`), which targets the same signature without touching the counts. Revisit together, not separately. |
| Read flags skipped | UNMAP, SECONDARY, QCFAIL, DUP, **SUPPLEMENTARY** (`--ff`) | hard-coded | htslib's default omits SUPPLEMENTARY, so split-read fragments were being counted: such an alignment places sequence from elsewhere at this position and can manufacture a minor allele. Added 2026-12-04. García-Marín 2026 excludes them as a stricter criterion for non-fixed calls; MAPQ 30 removes many but not all. Orphan reads stay skipped (no `-A`). |
| Indels | skipped (`-I`) | hard-coded | Project choice: the estimator uses SNPs only. |
| Depth cap | 100,000 (effectively none) | `max_depth` | Project choice. Lee 2020 flags silent downsampling at depth as a real trap (GATK defaults to 250); Colangeli median depth is ~447×. |
| Pre-filter: minor allele reads | ≥ 3 | `prefilter_min_alt` | **Project choice, no source.** It exists to keep `bb_sites.tsv` small while never binding above a cutoff applied later in R, not to call anything. Published *calling* minima are all higher: Trauner 2017 ≥ 5 reads, Colangeli 2020 ≥ 4 per strand, Walter 2025 ≥ 5× per allele. |
| Pre-filter: minor allele frequency | ≥ 0.5% | `prefilter_min_af` | **Project choice, no source.** Half the loosest flat T we would use (1%), so the pre-filter stays below every R cutoff. Published floors: Trauner 2017 1.5%, McCrone 2018 2%, Sobel Leonard 2017 3%; Walter 2025 found 2% best for this cohort. |

**Applied in R** (seconds to change, no re-run):

| Threshold | Default | Setting | Where it comes from |
|---|---|---|---|
| Flat calling threshold T | 1% | `as_bb_input(T=)`, `fit_bb(T=)` | Sobel Leonard 2017 used 3%; Trauner 2017 1.5%; Walter 2025 found 2% maximised household-link prediction in the Colangeli cohort. Choose T together with `min_depth`, and sweep it (`R/run_vb_sweep.R`). |
| Minimum reads for a call | 3 | `call_sites(min_alt=)` | Project choice; matches the pre-filter so the two cannot disagree. |
| Minimum depth, both hosts | 20 | `min_depth` | Martin 2018 (DP > 20) and Lee 2020 (DP ≥ 20); Vargas 2021 uses 25. |
| Donor frequency window | **10–89%** | `min_donor_af`, `max_donor_af`, `DONOR_AF_WINDOW` | **Narrowed 2026-12-04** from the three inconsistent values previously in the code (0.01–0.99 in `as_bb_input`, 0.05–0.95 in `nb_fit_bb`, `qc_sites`, `recurrent_regions` and `site_breakdown`), now one constant used by all of them. The value is the non-fixed definition in García-Marín 2026, who report false positives against a common reference reaching AF 0.85 — so the previous windows ran well into the range where a call cannot be trusted. Comparable: Martin 2018 10–90%, Lee 2020 5–95%. Still the single biggest lever on Nb (`docs/filter_sensitivity.md` §1), so report it with any estimate. |
| Donor-called sites only | on | `require_donor_call` | Sobel Leonard 2017: the estimator conditions on variants seen in the donor. |
| PE/PPE sites | dropped | `exclude_pe_ppe` | Every Mtb within-host study excludes them (Trauner, Martin, Lee, Vargas, Séraphin, Colangeli). Mask is mtb-call2's own BED. |
| Artefact region masks | **on**: Séraphin 2026 Table S3 (45 positions) **+** Marin 2022 refined low-confidence regions (773 regions, 4.0% of the genome). `NULL` switches them off | `qc_sites(mask_bed=)`, `default_mask_paths()` | **Both published and both derived outside this cohort**, which is why they can be defaults. They catch different things: Séraphin's are minority-frequency artefacts (10–40% MAF, our working range); Marin's are regions where short reads disagree with a long-read assembly, across 36 isolates spanning lineages 1–6 and 8. Marin's is cross-lineage by construction — the test Séraphin's pipeline applies and a single-lineage cohort cannot run — but it was benchmarked on *consensus* calling, so it is a lower bound for us, and indeed catches only 19 of Séraphin's 45 positions. Together: 35% of rows, largest pair 25% (vs 18% unmasked). `docs/filter_sensitivity.md` §3. |
| Proximity de-clustering | **on**, 20 bp, within pair | `qc_sites(declust_bp=)` | Both reference cohorts do this and we did not: Colangeli 2020 excluded "SNPs within a window of 12 bases" (MTBseq's default, citing Walker 2013), Séraphin 2026 uses 20 bp within sample. Independent mutations in 4.4 Mb essentially never land that close; one misaligned read stack yields several apparent SNVs in a narrow window at once. 12 and 20 bp give the same estimate here, so the window is not a live choice. Applied **before** the recurrence count, since most of what that rule finds on raw data is clustered calls. Costs 53% of what the masks leave and raises the largest pair from 25% to 44% — the single most expensive filter in the set. `docs/filter_sensitivity.md` §3. |
| Low pileup mappability | **off**; shipped as `assets/marin2022_rlc_lowpmap.bed.gz` | `qc_sites(mask_bed=)` | Marin 2022 AF14, RLC plus low pileup mappability, 6.3% of the genome. Off because this cohort cannot afford it: 52% of rows on its own, largest pair 31%. A sensitivity check, not a default. |
| Recurrence: our own derived mask | **off**; candidates derived at ≥ 5 of 24 pairs, merged at 500 bp | `recurrent_regions(min_pairs=, merge_gap=, pad=)` → `qc_sites(mask_bed=)` | **Project choice, no derivation at all** — the 5 entered as a bare default and no comment or commit justifies it. The data does not pick it out either: the recurrence distribution is bimodal with its cliff at 2 pairs (586 of 788 positions occur in one pair), so 5 sits on a plateau. Nor is it the lever it looks like — the mask still drops 38% of rows at `min_pairs = 13`. Cross-check: Séraphin 2026 (Ghana) masks positions recurrent in ≥ 10 of the 97 patients that passed their QC, and 20 of their 45 positions fall inside our regions; ours is proportionally stricter (21% vs 10% of cohort). The evidence that these positions are artefacts does *not* rest on the count: they are seven times more likely to sit on one strand (37% vs 5% for pair-unique) and fall into 57 clusters at 500 bp. `docs/filter_sensitivity.md` §3. |
| Recurrence: count rule | **off** (`FALSE`); ≥ 5 *other* pairs when on | `qc_sites(drop_recurrent=, recurrent_min_pairs=)` | **Project choice, no source**, and the same unjustified 5 as above. Leave-one-pair-out, so a pair's own datum never justifies dropping it. Reads the threshold off the cohort being analysed, so prefer the region mask for a headline number and use this to show the two agree. Drops 1,985 of 2,713 rows, and unevenly across pairs. `docs/filter_sensitivity.md` §3, §5. |
| Strand: weaker-strand fraction | **off** (`0`) | `qc_sites(min_weaker_strand_frac=)` | **Source found: Séraphin 2026, Table S1a** — "strand balance >= 0.100 (fixed conservative strand-bias filter; the weaker strand carries >= 10% of minor-allele reads)". A note here previously claimed this was standard, and a search on 2026-12-04 failed to trace it; it is traceable, to the same preprint the default recurrence mask comes from. `site_breakdown.R` already defaults to 0.10. Our own sweep over 0, 0.05, 0.10, 0.20 moves the site-wise estimate 19 → 17 while dropping 934 of 2,713 sites. Context: pair-unique donor sites sit at a median weaker-strand fraction of 0.42, near the 0.5 a real variant should give, while 62% of donor sites at 1–5% frequency are one-stranded. `docs/filter_sensitivity.md` §4. |
| Strand: reads on each strand | **off** (`0`) | `qc_sites(min_strand_reads=)` | The simpler "at least k reads each way" form, and the one with published Mtb values: Séraphin 2019 ≥ 1 per strand, Trauner 2017 ≥ 2 per strand (with ≥ 5 reads total), Colangeli 2020 (MTBseq) ≥ 4 per strand. Any of the three is defensible; none is applied unless you set it. |
| False calls per sample | 1 | `calibrate_floor(fp_per_sample=)` | **Project choice**: one expected false call per genome per sample, for the optional calibrated floor. |

Both recurrence rules and both strand rules are **off unless you switch them on**: the only filters `as_bb_input()` applies by default are the donor call, PE/PPE, depth and the donor frequency window. Note one disagreement to settle: `filter_sensitivity.md` §4 concludes the strand filter is "worth keeping as a default", but `qc_sites()` defaults both strand thresholds to 0.

Two rules tie these together: every cutoff applied in R must be at or above the pre-filter (3 reads, 0.5%), or sites are missing silently; and `as_bb_input()` and `fit_bb()` must be given the same cutoff, or the threshold correction is wrong. The first is now enforced: `read_bb_sites()` reads the pre-filter back from `bb_pair_summary.tsv` and `as_bb_input()` refuses a lower T.

### Read and base quality filters

Detail on the first three rows above. A read or base that fails them is not counted anywhere, in `bb_sites.tsv` or in `minor_hist.tsv`.

- **Mapping quality** is per read: the aligner's confidence that the read belongs at this locus. Low in repeats, paralogues and PE/PPE. mtb-call2 applies no MAPQ filter, so ours is the only one.
- **Base quality** is per base: only that base is dropped, the rest of the read still counts.
- **BAQ** lowers base qualities where the *alignment* is uncertain, mainly near indels. It was designed to suppress false positives in germline SNP calling and is aggressive, removing real low-frequency alt reads along with artefacts.
- bcftools defaults: reads flagged unmapped, secondary, QC-fail or duplicate are skipped (mtb-call2 marks duplicates without removing them), as are read pairs that are not properly paired. Overlapping mates are counted once.

Where the thresholds come from:

| Study | MAPQ | BQ |
|---|---|---|
| Trauner et al. 2017, *Genome Biol* ([10.1186/s13059-017-1196-0](https://doi.org/10.1186/s13059-017-1196-0)) | > 30 | > 20 |
| Vargas et al. 2021, *eLife* ([10.7554/eLife.61805](https://doi.org/10.7554/eLife.61805)) | mean > 30 | mean > 20 |
| Martin et al. 2018, *Microb Genom* ([10.1099/mgen.0.000217](https://doi.org/10.1099/mgen.0.000217)) | > 30 | QUAL > 50 |
| Lee et al. 2020, *eLife* ([10.7554/eLife.53245](https://doi.org/10.7554/eLife.53245)) | RMS > 30 | > 50 |
| Séraphin et al. 2019, *EBioMedicine* ([10.1016/j.ebiom.2019.08.010](https://doi.org/10.1016/j.ebiom.2019.08.010)) | not reported | > 20 |
| Colangeli et al. 2020, *Nat Commun*, MTBseq ([10.1038/s41467-020-18699-9](https://doi.org/10.1038/s41467-020-18699-9)) | not reported | ≥ 20 |

Trauner 2017 is the closest match to this pipeline (within-host frequencies from ~1000× data) and backs its thresholds with an error analysis. Marin et al. 2022, *Bioinformatics* ([10.1093/bioinformatics/btac023](https://doi.org/10.1093/bioinformatics/btac023)), the one benchmark of the MAPQ threshold in Mtb, found MAPQ ≥ 40 gave 99.1% precision and 85.8% recall. No Mtb paper discusses BAQ, but MTBseq (`samtools mpileup -B`) and TB-Profiler (`bcftools mpileup -B`) both turn it off.

Not covered: those studies find that false minority variants come mostly from soft-clipped reads, variants seen only near read ends, and strand bias (Martin 2018, Trauner 2017, Lee 2020). Strand bias is filtered in R (`qc_filters.R`); soft-clipping and read position are not handled yet.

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
  - strand-split counts for both alleles (`*_ref_fwd`, `*_ref_rev`, `*_alt_fwd`, `*_alt_rev`), which together give the 2×2 table a Fisher strand-bias test needs;
  - `donor_prefilter` / `recipient_prefilter`: whether the allele passed the pre-filter in that host;
  - `mask_pe_ppe`.

  It has **no `called_in_*` columns**. `call_sites()` adds them.
- `minor_hist.tsv`: `sample_id, depth, minor, n_positions` over unmasked positions, one copy per sample.
- `bb_pair_summary.tsv`: per pair, candidate sites (total, by host, both, donor outside the mask), unmasked positions covered, and genome-wide median depth per host. Check this first.

  It also records the settings the run used, repeated on every row: `mask_file`, `mask_md5`, `mask_regions`, `prefilter_min_alt`, `prefilter_min_af`, `min_mapq`, `min_baseq`. `read_bb_sites()` attaches these to the sites table (`bb_provenance(sites)`), `as_bb_input()` refuses a T below the recorded pre-filter, and `call_sites()` clamps to the recorded `min_alt` instead of a hard-coded 3. A results directory written before this warns once on read.
- `pairs/<pair_id>/`: the per-pair candidate counts and minor-allele-depth distributions, kept for debugging.

## Calling variants: flat threshold (default) or calibrated floor

The same question comes up twice: is a donor variant real, and is a donor variant still detectable in the recipient? Both need a cutoff below which a few reads could be sequencing error. There are two ways to set it. Both give a different cutoff *in reads* at every site, because depth differs between sites. They differ in what stays fixed.

**Flat threshold (default).** One frequency T for every site, as in Sobel Leonard et al. The cutoff in reads is `ceiling(T × depth)`. It is simple and standard, but the false-call rate it implies changes with depth: a T that is safe at 100× is stricter than necessary at 1000×. Choose T together with `min_depth`, and use `calibrate_floor()` to check that T is above the error floor at the depths you keep.

**Calibrated floor (option).** You fix a false-positive budget instead (`fp_per_sample`, default 1 expected false call per sample genome-wide), and `calibrate_floor()` works out the cutoff at each depth:

1. It fits a beta-binomial (error rate and between-position overdispersion) to the minor-allele counts in `minor_hist.tsv`, per sample and per depth band (8 bands with equal numbers of positions). The fit is truncated at 2% (at least 4 reads), so real iSNVs and fixed differences don't inflate it.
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
fl    <- calibrate_floor(read_minor_hist("code/bottleneck_prep/results/colangeli/minor_hist.tsv"))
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
