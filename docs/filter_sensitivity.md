# Site filtering and the bottleneck estimate

> **Superseded input.** Everything below was run on the earlier, LoFreq-based
> `bb_sites.tsv`, where candidate sites were LoFreq calls and fixed
> differences from H37Rv were included. The pipeline no longer uses LoFreq:
> sites are now called in R with `call_sites()` (`R/calibrate_floor.R`), with a
> flat frequency threshold by default or a floor calibrated on each sample's
> error rate. `calibrate_floor()` also gives a way to check the lower frequency
> bound that section 7 questions. The numbers need regenerating on the new
> table; the reasoning about linkage, recurrence and polarisation carries over.

Sensitivity analysis of the site-selection choices feeding the Nb estimate,
run entirely from the existing `results/bb_sites.tsv`. The Nextflow pipeline
was not modified and not re-run.

## Bottom line

**Nb = 33 should not be reported as it stands.** It comes from the one
configuration in the entire sweep with every filter switched off, and it is
the highest value of all 28 ViralBottleneck cells. 80% of the sites feeding it
are fixed differences from H37Rv that carry no bottleneck information.

A number near 33 *is* defensible, but by a different route: the clone-blocked
fit with recurrence masking lands at **30 to 40**. The agreement is a
coincidence of two errors cancelling. Omitting the linkage correction pushes
the estimate down; omitting the artefact filters pushes it up.

The estimate is **not robust to the choice of linkage model**, which moves it
further than all four site filters combined. It is robust to the strand filter
and to the variant-calling threshold.

## What was run

| sweep | cells | fits | output |
|---|---|---|---|
| ViralBottleneck, pooled and per-pair | 28 | 56 | `results/sweep_vb/vb_grid.tsv` |
| In-house beta-binomial, crossed grid | 240 | 720 | `results/filter_grid/grid.tsv` |

The in-house grid crosses donor frequency window (1.00, 0.99, 0.95, 0.75,
0.50) x weaker-strand fraction (0, 0.05, 0.10, 0.20) x recurrence masking
(off, >= 5 pairs, >= 10 pairs) x variant-calling threshold (0.005, 0.01, 0.02,
0.05) x linkage (site-wise, clone-blocked, pair-level). Figure:
`results/filter_grid/filter_grid.png`.

The in-house path is primary because it tests identifiability on the profile
likelihood and can block sites by clone. ViralBottleneck exposes neither.

## 1. The donor frequency window is the whole story

Of 20,698 called non-PE/PPE sites, 16,530 sit above donor frequency 0.95 and
12,270 above 0.99. Those are fixed reference differences, not within-host
polymorphisms, and they dominate the unfiltered site set.

| max_donor_af | sites | site-wise Nb |
|---|---|---|
| 1.00 | 19,190 | 70 |
| 0.99 | 6,973 | 55 |
| 0.95 | 2,713 | 19 |
| 0.75 | 2,563 | 19 |
| 0.50 | 2,348 | 19 |

The window has exactly one job, excluding near-monomorphic sites, and 0.95
does it. Tightening further removes 365 sites and moves nothing. The brief's
suggested 0.75 and 0.50 are not worth carrying.

Tightening further is also conceptually wrong. Which allele is ref and which
is alt is fixed by H37Rv and says nothing about within-host dynamics, so a
donor at 0.80 and a donor at 0.20 are the same observation with the labels
swapped. A cap below 0.5 keeps one and drops the other.

This is why the window is inert for every blocked fit: `polarize_sites()`
folds frequencies above 0.5 first, so any cap at or above 0.5 is a no-op.
Identical site counts and identical Nb appear in all 16 blocked slices.
`nb_fit_bb()` now warns rather than returning five identical rows in silence.

## 2. Linkage moves the estimate further than any filter

On the same 2,713 sites, at the same threshold:

| linkage | blocks | Nb | pair bootstrap | pairs censored |
|---|---|---|---|---|
| site-wise | 2713 | 19 | 14 to 30 | 0 of 24 |
| clone-blocked | 36 | 140 | 70 to 200 | 13 of 24 |
| pair-level | 24 | 110 | 90 to 190 | 15 of 24 |

Mtb does not recombine, so the site-wise fit credits one independent draw per
site and overstates precision badly. But the blocked fits here are not
estimates: more than half the pairs never bound Nb from above.

Across the whole grid the site-wise estimate spans 8 to 75, clone-blocked 19
to 140, pair-level 30 to 150.

## 3. Recurrence masking is what makes the blocked fit identifiable

This was the unexpected result. Masking positions polymorphic in >= 5 other
pairs, leave-one-pair-out, barely touches the site-wise number but transforms
the blocked one.

| recurrence | site-wise Nb | clone-blocked Nb | censored (clone) |
|---|---|---|---|
| off | 19 | 140 | 13 of 24 |
| >= 10 pairs | 16 | 30 | 9 of 24 |
| >= 5 pairs | 15 | 40 | 4 of 24 |

Recurrent positions appear in donor and recipient alike, which reads as
faithful transmission and pushes Nb up. Removing them both lowers the blocked
estimate and lets most pairs bound it from above.

### Where the five-pair threshold comes from

Nowhere. `min_pairs = 5` has no derivation: it appears as a bare default in
`qc_filters.R` (as both `recurrent_min_pairs` and the `recurrent_regions`
argument), `site_breakdown.R`, `run_qc_comparison.R` and
`plot_qc_comparison.R`, and entered in commit 71c04c7, whose message does not
mention it. Treat it as unjustified in the same way as the lower frequency
bound in section 7.

The data does not pick out 5 either. Positions by the number of the 24 pairs
polymorphic there, over the 788 candidate positions:

| pairs | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8-11 | 12 | 13-22 | 23 | 24 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| positions | 586 | 24 | 14 | 13 | 8 | 5 | 19 | 29 | 38 | 28 | 22 | 2 |

The distribution is bimodal and the cliff is at **2**, not 5: 586 of 788
positions occur in exactly one pair, and the count then collapses to 24. Any
threshold at or above 2 separates the two modes, so 5 sits in the middle of a
plateau where the choice hardly registers. The clumps at 7, 12 and 23 pairs
are what whole mismapped windows recurring together in the same set of pairs
would look like.

More importantly, the threshold is not the lever it appears to be. Because the
recurrent mass sits at 12 and 23 pairs rather than near the cutoff, raising it
barely tames the mask:

| `min_pairs` | positions masked | rows dropped | largest pair's share |
|---|---|---|---|
| 2 | 202 | 78% | 63% |
| 3 | 178 | 77% | 59% |
| **5** | **151** | **73%** | **52%** |
| 6 | 143 | 72% | 50% |
| 8 | 119 | 66% | 43% |
| 10 | 113 | 64% | 41% |
| 13 | 52 | 38% | 27% |

Rows are the 2,713 analysable donor sites; the last column is the largest
pair's share of what survives, against 18% with no mask. Even at 13 pairs,
over half the cohort, the mask still removes 38% of rows, and concentration
stays above 40% up to `min_pairs = 10`. The consequence for section 5 is that
the concentration problem **cannot be tuned away through `min_pairs`**: it
only eases once the rule has stopped meaning "recurrent".

Restricting our windows to the 15 that contain a Seraphin Table S3 position
reaches 34% of rows at 25% concentration, which no setting above does, but it
is a hybrid and not an external filter: those 15 windows mask 89 distinct
positions, only 20 of them theirs, so 78% of what it removes rests on our own
clustering. Of the 912 rows it drops, 273 are at one of their positions, 639
are inside our windows but not at their positions, and a further 10 rows at
their positions outside our windows are not dropped at all. Applying their 45
positions alone — their actual method — drops 283 rows at 20% concentration.

### Why these positions are believed to be artefacts

The rule rests on the premise that a real within-host variant should almost
never land on the same base in unrelated households, so a position recurring
across pairs is an artefact. Two signals independent of the recurrence count
support it.

They carry a strand signature that pair-unique positions do not. Donor sites
with at least 5 variant reads:

| position seen in | sites | median weaker-strand fraction | one strand only |
|---|---|---|---|
| 1 pair | 581 | 0.42 | 5% |
| 2 to 4 pairs | 142 | 0.22 | 23% |
| 5 to 19 pairs | 1,221 | 0.25 | 15% |
| 20 or more pairs | 764 | 0.28 | 37% |

A real heterozygous variant should sit near 0.5, which is where the
pair-unique positions sit. The most recurrent ones are seven times more likely
to rest on a single strand.

They are also clustered rather than scattered. The 151 positions fall into 57
groups at 500 bp with a median gap of 21 bp, and the largest group holds 34 of
them. Convergent selection at distinct loci would not look like this; local
mismapping does.

### Independent replication in another cohort

Seraphin et al., a Ghanaian cohort of 83 patients (bioRxiv 2026.05.27.727477),
apply the same idea under the name "candidate band recurrence mask", for the
same stated reason: positions recurring across unrelated patients at
intermediate frequency, dispersed across many genes, read as systematic
reference-mapping discordance rather than shared biology. They mask positions
recurrent in at least 10 patients and list the 45 in their Table S3. Their
analytic cohort is 83 patients, but the mask was derived before the
restriction to it: their highest per-position count is 88, so the denominator
is the 97 patients that passed sequencing QC, not 83.

Those 45 overlap ours heavily, which is strong evidence given that the two
cohorts share no patients and sit on different continents.

| | count |
|---|---|
| their masked positions | 45 |
| present at all among our 788 candidate positions | 25 |
| of those, flagged by our rule as well | 20 |
| our 151 within 150 bp of one of theirs | 56 |
| our recurrent observations those 56 carry | 827 of 1,985 |

Three of our five largest clusters land on loci they name. Our 34-position
cluster at 2,631,495 to 2,631,977 contains their plcA position. Our
9-position cluster at 2,266,487 to 2,266,624 sits among their three Rv2020c
positions. Our 7-position cluster beginning at 1,612,595 starts 10 bp after
their Rv1435c position. That also settles the convergent-selection
alternative for these loci without needing a local annotation.

Three things they do that this analysis does not:

- They exclude resistance-associated genes from masking, so drug-driven
  recurrence is retained. We have no annotation and cannot.
- They de-cluster within a sample, dropping any variant within 20 bp of
  another in the same specimen, and exclude specimens where at least 80% of
  calls are clustered. Our median gap between recurrent positions is 21 bp,
  right at that threshold, and we do neither.
- They set the detection floor empirically per depth stratum from their own
  monomorphic sites rather than using one flat frequency cut.

De-clustering is the convergent practice, and the source cohort did it too.
Colangeli 2020's own methods exclude "SNPs within a window of 12 bases", along
with repetitive regions, PE/PPE and drug-resistance genes. So both the cohort
this analysis reuses and the cohort that replicates the recurrence finding
apply a within-sample proximity rule, and we apply none. On our data, dropping
a donor site within 12 bp of another site in the same pair removes 1,240 of
2,713 rows (46%) and leaves the largest pair at 28%, against 18% unmasked;
at 20 bp it is 1,351 rows (50%). That is a bigger filter than any recurrence
rule considered here and it is worth testing properly.

De-clustering also removes most of what our recurrence rule finds, which says
our 151 positions are largely the artefact class their pipeline deletes before
it ever counts recurrence. Counting recurrence at >= 5 pairs the way Seraphin
counts it, in their candidate band of 0.02 to 0.50 minor-allele frequency:

| pipeline | rows in band | recurrent positions | rows the mask would drop |
|---|---|---|---|
| ours: AF 0.05-0.95, no de-clustering | 2,713 | 151 | 1,985 |
| their band, no de-clustering | 3,132 | 188 | 2,460 |
| their band + 20 bp de-clustering | 1,480 | **73** | 916 |

188 recurrent positions become 73 once clustered calls are removed first, which
is the same order as their 45. No pair of ours is cluster-dominated by their
rule (frac_clust >= 0.80 and >= 50 calls), so that step changes nothing here.
De-cluster first, then count: the recurrence rule should be applied to
de-clustered data, not raw.

### What published region masks leave for the recurrence rule to do

The masks shipped in `assets/` are stacked on the PE/PPE mask, which is always
applied. "Recur. pos" counts positions still polymorphic in >= 5 pairs after
masking, and "its rows" is what a recurrence mask would then remove.

| mask | rows | dropped | top pair | recur. pos | its rows |
|---|---|---|---|---|---|
| none (baseline) | 2,713 | 0% | 18% | 151 | 1,985 |
| + Séraphin 45 | 2,430 | 10% | 20% | 131 | 1,712 |
| + Marin RLC | 1,882 | 31% | 24% | 103 | 1,215 |
| + Marin RLC+lowPmap | 1,315 | 52% | 31% | 61 | 722 |
| **+ Séraphin + RLC (default)** | **1,772** | **35%** | **25%** | **96** | **1,109** |
| + Séraphin + RLC+lowPmap | 1,219 | 55% | 33% | 55 | 628 |
| + that + 20 bp de-clustering | 763 | 72% | 48% | 18 | 211 |

Adding proximity de-clustering on top (the default stack, "D" below) gives the
estimate as well. The site-wise fit barely moves across any of this; the
blocked fit, which is the one these filters are for, falls steeply and then
settles:

| stack | rows | top pair | Nb site-wise | Nb blocked |
|---|---|---|---|---|
| PE/PPE only | 2,713 | 18% | 19 | 140 |
| + Séraphin | 2,430 | 20% | 18 | 100 |
| + Séraphin + RLC | 1,772 | 25% | 18 | 70 |
| **D: + 20 bp de-clustering (default)** | **825** | **44%** | **15** | **55** |
| D with 12 bp instead of 20 | 872 | 43% | 15 | 55 |
| D plus RLC+lowPmap | 763 | 48% | 14 | 55 |

The blocked estimate **has not converged at 70**: it is still falling when the
masks stop, and only settles once de-clustering is in, where three different
stacks and two de-clustering windows all give 55. That is why the default
includes de-clustering — reporting 70 would be reporting a number a further
published, independently motivated filter moves. The window is not a live
choice: 12 bp and 20 bp agree.

**Do not read the plateau at 55 as convergence on the truth.** Every stack that
plateaus shares one global reference and one family of filter, so they share
whatever false positives that family leaves, and García-Marín 2026 measures how
much that is: against a common reference, 82% of non-fixed calls were false
positives under an annotation-based mask, and **69.7% under a refined mask
adapted from Marin et al. — the mask this pipeline now applies**. Their
patient-specific-reference comparison is the only thing that moved the number,
and under it "masking filters may not be necessary". A plateau across filters of
one family marks where our filters run out, not where the artefacts do, and
false positives shared by donor and recipient inflate Nb. Treat 55 as an upper
bound, not an estimate.

The cost is real and must be reported with the estimate: de-clustering removes
53% of what the masks leave and takes the largest pair from 25% to 44% of the
surviving evidence. Nb = 55 needs its bootstrap interval and its pair
composition stated alongside it, not a bare point estimate.

Two further conclusions, and the first contradicts what we expected.

**Region masking does not dissolve the recurrence problem.** Even with both
default masks applied, 96 positions still recur in >= 5 pairs and carry 1,109
of the 1,772 surviving rows. The recurrent class is largely *not* the class a
mappability or consensus-accuracy mask identifies, which is consistent with
Marin's mask being benchmarked on consensus calls while this artefact lives
below consensus. Recurrence remains an open question, not a solved one.

**The filters are not jointly affordable on 24 pairs.** Each one is defensible
on its own, but stacking the well-justified external masks lands in the same
place as the circular cohort-derived mask it was meant to avoid: 72% of rows
gone and the largest pair at 48% of what remains, against our own mask's 73%
and 52%. The binding constraint is cohort size, not filter choice. Pick the
cheapest defensible stack for the headline number, report the rest as
sensitivity, and do not read a filter combination that leaves half the evidence
in one pair as a more careful analysis.

Note also why Colangeli never had to confront recurrence: MTBseq called only
SNPs "supported by at least 75% of the reads". Their analysis never looked
below 75% frequency, so the artefact class Seraphin describes, which sits at
10-40% MAF, could not appear in it. The problem is created by reanalysing
their data at low frequency, which is what this project does.

One thing we do that they do not: leave-one-out. Their rule counts every
patient including the one being judged. At 83 patients and a cutoff of 10 that
is a minor effect; at 24 pairs and a cutoff of 5 it is not.

Scale is the caution. They mask 45 positions and remove about a third of
candidate calls; we mask 151 and remove 73% of observations. Their cutoff is
10% of the cohort it was derived from (10 of 97) and ours is 21% of ours
(5 of 24), so our bar is proportionally
higher and yet takes far more data, because our recurrent positions are much
denser, averaging 13 of 24 pairs each.

Read this together with section 5. The rule drops 1,985 of 2,713 rows, and it
drops them very unevenly across pairs, so the site-wise column above is
resting on a site set that is half COL_006 by the last row. The blocked column
is not, which is why it is the one being recommended.

## 4. Strand filtering and the calling threshold barely matter

Across weaker-strand fractions of 0, 0.05, 0.10 and 0.20 the site-wise
estimate moves from 19 to 17, dropping 934 of 2,713 sites. Across
variant-calling thresholds of 0.005 to 0.05 it stays within 18 to 19. Neither
axis changes any conclusion. The strand filter is still worth keeping as a
default, because it is removing sites with a known artefact signature at
almost no cost to the estimate.

## 5. Joint filtering concentrates the evidence into one pair

This is the main caveat on the tightest settings, and it is not visible in the
pooled site count.

| | maf 0.95 only | plus recurrence k=5 | plus strand 0.10 |
|---|---|---|---|
| sites | 2,713 | 768 | 694 |
| median per pair | 102 | 15 | 14 |
| minimum per pair | 62 | 3 | 3 |
| pairs under 10 sites | 0 | 7 | 7 |
| share held by COL_006 | 18% | 50% | 54% |

Recurrence masking does nearly all of this on its own; the strand filter adds
four points. The rule removes 81 of COL_006's 499 sites, 16%, and 1,827 of the
other 23 pairs' 2,214, 83%. The asymmetry is by construction rather than by
accident: the rule keeps positions polymorphic in few pairs, and a mixed
infection is exactly a pair whose variants sit at positions no other pair
shares.

So under recurrence masking the site-wise pooled estimate is dominated by
COL_006, the pair already suspected of mixed infection. The clone-blocked fit is not,
because COL_006's 377 sites collapse to 2 blocks of the 70. The pair holds 54%
of the sites and 3% of the evidence. That is an independent argument for
treating the blocked fit as primary.

## 6. What is not an estimate

A pair whose profile log-likelihood has not fallen by 1.92 before the grid ends
does not exclude arbitrarily large Nb, and its value is a censored observation.
Testing where the argmax lands instead is far too weak: a likelihood can peak
low and never fall away. On unfiltered sites the argmax test flags 3 pairs
where 13 are genuinely unbounded.

The same undercount affects the ViralBottleneck sweep, which exposes no
profile. Taking the upper confidence limit at the search bound instead raises
the censored count in all 28 cells, from 0 to 7 pairs up to 2 to 8.

The search bound itself was raised from 200 to 1000. At 200 four pairs were pinned at the
bound; at 1000 none is, and the interior maxima land at 260 to 340.

## 7. The lower frequency bound, which was never justified

Everything above held the lower bound at 0.05. That was inherited, not chosen,
and it turns out to carry as much weight as the upper bound.

| min donor AF | site-wise Nb | clone-blocked Nb | clone-blocked, k=5 |
|---|---|---|---|
| 0.02 | 25 | 190 | 80 |
| 0.03 | 22 | 160 | 80 |
| 0.05 | 19 | 140 | 40 |
| 0.10 | 13 | 90 | 40 |

Two cautions on reading that table.

The 0.02 and 0.03 rows are confounded for the blocked fits. Polarisation folds
frequencies above 0.5, so for a blocked fit the lower bound is also the upper
bound: a floor of 0.02 is a window of 0.02 to 0.98 on the raw frequency, and
near-fixed sites re-enter through the fold. That is visible in the site counts,
4,535 blocked against 3,497 site-wise at a floor of 0.02, where at 0.05 both
are 2,713. Part of the rise to 190 is the same near-fixed contamination that
inflated the original estimate.

Within the uncontaminated range the recommended cell is stable, giving 40 at
both 0.05 and 0.10. But the range tested is narrow, and the site-wise estimate
moves by a factor of two across the whole sweep.

The principled fix is not a sweep. Seraphin et al. set the floor empirically
per depth stratum from the error observed at their own monomorphic positions,
reaching floors of 2 to 34 alternate reads and detectable frequencies of 0.014
to 0.026. At this cohort's median donor depth of 371, a flat 0.05 demands about
20 alternate reads, roughly four times their floor at comparable depth. The
flat cut is therefore discarding variants their calibration says are detectable.

That calibration cannot be reproduced from `results/bb_sites.tsv`. The file
holds 7,122 positions, 0.16% of the genome, and only called sites, so the
monomorphic background the method needs was never written out. Their strata
use 8,863 to 107,279 monomorphic positions each; this table has 578 rows below
0.02. Producing it means a pipeline change, which was out of scope here.

## Recommendation

Report the **clone-blocked fit with the donor window at 0.95 and recurrence
masking at k = 5**: Nb = 35 to 40, pair bootstrap 21 to 45, with 4 of 24 pairs
censored and that number stated.

Report the site-wise estimate of 12 to 19 beside it as the lower bound of the
linkage bracket, never alone, and never as the headline. Do not report a
profile interval from the site-wise fit; it collapses to a point because it
treats thousands of linked sites as independent.

Keep `max_donor_af = 0.95`, the strand filter at 0.10, and recurrence masking
at k = 5. Drop the 0.75 and 0.50 windows from the analysis.

Treat the lower bound of 0.05 as provisional, not settled. Section 7 shows it
moves the site-wise estimate by a factor of two, and it has never been
calibrated against this cohort's own error process.

Fix the primary estimator before looking at any more variants of this grid.
Every number above is available under several defensible analyses, and
choosing among them after seeing them is how a sensitivity analysis turns into
a search.

## Reproducing

```sh
cd R
Rscript run_filter_grid.R      # 720 fits, ~36 min, resumable
Rscript run_vb_sweep.R         # 28 ViralBottleneck cells, ~2 h, resumable
Rscript -e 'source("sweep_viralbottleneck.R"); source("plot_filter_grid.R")
            plot_filter_grid(read_filter_grid(), "../results/filter_grid")'
Rscript test_qc_filters.R      # 84 checks
```
