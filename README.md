# *M. tuberculosis* transmission bottleneck data preparation

Pipeline to prepare within-host variant data from epidemiologically linked donor–recipient pairs for transmission bottleneck estimation. It takes per-sample BAMs produced by [mtb-call2](https://github.com/ksw9/mtb-call2), counts alleles at every position in both members of each pair, and outputs a single table ready for beta-binomial bottleneck estimators, together with a per-sample minor-allele-depth distribution (depth × minor-allele count) from which R fits the variant-calling floor. No variant caller is used. The pipeline is written in Nextflow.

> **Status: caller-free version, not yet run on real data.** An earlier version took candidate sites from LoFreq and was run on the Colangeli cohort. The current version (whole-genome pileup, calibrated floor) has only been tested on synthetic data: simulated reads with known allele frequencies and sequencing errors on a small test genome, under Nextflow 25.04 and 26.10. Please check results carefully and report issues.

## Pipeline steps

* **COUNT_PAIR** (per pair)

  * Counts reference/alternate reads at every covered position in **both** samples with one whole-genome bcftools mpileup.

  * Keeps positions where either sample has a minor allele above a permissive pre-filter (≥ 3 reads and ≥ 0.5%). Variants lost in transmission are kept as zero counts at the real depth.

  * Tabulates each sample's minor-allele-depth distribution (depth × minor-allele count over unmasked positions).

* **BUILD_BB_TABLE** (all pairs)

  * Combines pairs into one table and flags sites in PE/PPE regions (flagged, not removed).

  * Writes a per-pair summary and one minor-allele-depth distribution per sample.

No variant calling, frequency threshold, depth filter or mask is applied in the pipeline. Variants are called in R: by default with a flat frequency threshold, or optionally against a floor calibrated from each sample's own error rate (`R/calibrate_floor.R`). Everything can be varied without re-running Nextflow. The slides in [docs/threshold_method.pptx](docs/threshold_method.pptx) explain both options with examples.

## Installation & set-up

1. Run [mtb-call2](https://github.com/ksw9/mtb-call2) on your samples. Only the BAMs are needed, so `run_lofreq = false` saves time.\
N.B. mtb-call2 does not keep BAMs by default: uncomment the `bam_files` lines in both the `publish:` and `output {}` sections of its **main.nf**.

2. Clone this repository.

```
git clone https://github.com/tm-pham/bottleneck_prep.git
```

3. Load Nextflow and your container tool (Apptainer/Singularity or Docker).

```
module load nextflow apptainer
```

## Running analyses

1. Create a tab-delimited **samplesheet**. It can be generated from an mtb-call2 results directory:

```
bin/make_samplesheet.sh /path/to/mtb-call2/results > samplesheet.tsv
```

| sample_id | bam |
| :---: | :---: |
| unique_sample_identifier | /full/path/sample_filtered.bam |

2. Create a tab-delimited **pairs** file, curated from the epidemiological data before looking at the sequences. Extra columns (cohort, dates, link type) are carried through to the output. See **assets/pairs_template.tsv**.

| pair_id | donor_sample_id | recipient_sample_id |
| :---: | :---: | :---: |
| unique_pair_identifier | donor_sample_identifier | recipient_sample_identifier |

3. Run the pipeline.

```
nextflow run main.nf -profile chpc \
  --samplesheet samplesheet.tsv \
  --pairs pairs.tsv \
  --reference /path/to/mtb-call2/resources/refs/H37Rv.fasta \
  --outdir results
```

N.B. Use `-profile docker` or `-profile local` outside CHPC. A synthetic test run is available with `python3 tests/make_test_data.py && nextflow run main.nf -profile test`.

4. Call variants, then estimate the bottleneck size in R, e.g. with [ViralBottleneck](https://github.com/BowenArchaman/ViralBottleneck) or `fit_bb()`:

```r
source("R/as_bb_input.R")
source("R/calibrate_floor.R")
source("R/viralbottleneck.R")
sites <- read_bb_sites("results/bb_sites.tsv")

# default: flat frequency threshold
sites <- call_sites(sites, 0.02)
run_viralbottleneck(sites, method = "Beta_binomial_Exact", variant_calling = 0.02, pooled = TRUE)

# check that the flat threshold is safe at your depths (and, optionally, use the calibrated floor instead)
fl <- calibrate_floor(read_minor_hist("results/minor_hist.tsv"), fp_per_sample = 1)
fl                                          # floor per sample at its median depth
```

## Outputs

<pre>
<b>results</b>
│
├── <b>bb_sites.tsv</b>
│   One row per pair × candidate site: read counts in donor and recipient, strand split, PE/PPE flag
│
├── <b>minor_hist.tsv</b>
│   Per sample: unmasked positions by depth × minor-allele count, for the calling floor
│
├── <b>bb_pair_summary.tsv</b>
│   Number of sites and genome-wide median depth per pair
│
└── <b>pairs</b>
    └── <b>pair_id</b>
        Per-pair candidate counts and minor-allele-depth distributions
</pre>

See [docs/details.md](docs/details.md) for column definitions, the two threshold options, estimator options and known limitations.

## License

Released under the [MIT License](LICENSE). The PE/PPE mask in `assets/H37Rv_ppe.bed.gz` is taken from [mtb-call2](https://github.com/ksw9/mtb-call2) and is not covered by this license.
