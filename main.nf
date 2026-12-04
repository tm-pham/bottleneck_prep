#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * bottleneck_prep
 * ---------------
 * Turns per-sample BAMs from mtb-call2 plus a hand-curated donor-recipient
 * pair list into one long table of allele counts per pair x site, ready for
 * the beta-binomial estimator (code/simulation/R/estimate.R).
 *
 * No variant caller is used. For every pair:
 *   1. bcftools mpileup counts alleles at every covered position in BOTH BAMs
 *   2. positions where either host has a minor allele above a permissive
 *      pre-filter are kept (so a donor iSNV absent in the recipient is
 *      recorded as k = 0 at depth n, not silently missing)
 *   3. a minor-allele-depth distribution (depth x minor-allele count over unmasked positions)
 *      is written for each host, to calibrate the calling floor in R
 * Then all pairs are combined into bb_sites.tsv, bb_pair_summary.tsv and
 * minor_hist.tsv.
 *
 * Which sites count as variants, and every threshold, depth filter or mask,
 * is decided in R (R/calibrate_floor.R, R/as_bb_input.R), so they can be
 * changed without re-running the pipeline.
 */

include { COUNT_PAIR     } from './modules/count_pair.nf'
include { BUILD_BB_TABLE } from './modules/build_bb_table.nf'

workflow {

    if (!params.samplesheet || !params.pairs || !params.reference) {
        error "Please provide --samplesheet, --pairs and --reference (see README.md)"
    }

    reference     = file(params.reference, checkIfExists: true)
    reference_fai = file("${params.reference}.fai", checkIfExists: true)
    mask_bed      = file(params.mask_bed, checkIfExists: true)
    pairs_file    = file(params.pairs, checkIfExists: true)

    // sample_id -> [bam, bai]. Extra columns (e.g. an old lofreq_vcf) are ignored.
    samples = channel
        .fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { r ->
            def bai = r.bai ?: "${r.bam}.bai"
            tuple(r.sample_id, file(r.bam, checkIfExists: true),
                  file(bai, checkIfExists: true))
        }

    // pair_id, donor_id, recipient_id
    pairs = channel
        .fromPath(params.pairs, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { r -> tuple(r.donor_sample_id, r.pair_id, r.recipient_sample_id) }

    // attach donor files, then recipient files
    pair_inputs = pairs
        .combine(samples, by: 0)                                        // donor_id, pair, recip, d_bam, d_bai
        .map { d, p, r, dbam, dbai -> tuple(r, p, d, dbam, dbai) }
        .combine(samples, by: 0)                                        // recip, pair, donor, d..., r_bam, r_bai
        .map { r, p, d, dbam, dbai, rbam, rbai ->
            tuple(p, d, r, dbam, dbai, rbam, rbai) }

    COUNT_PAIR(pair_inputs, reference, reference_fai, mask_bed)

    BUILD_BB_TABLE(
        COUNT_PAIR.out.tables.map { it[1..2] }.flatten().collect(),
        pairs_file,
        mask_bed
    )
}
