process BUILD_BB_TABLE {

    // Combine all pairs into one long table (one row per pair x site x alt allele),
    // a per-pair summary, and one error histogram per sample. Base R only.

    label 'rscript'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path tables
    path pairs
    path mask_bed

    output:
    path "bb_sites.tsv",        emit: sites
    path "bb_pair_summary.tsv", emit: summary
    path "error_hist.tsv",      emit: hist

    script:
    """
    build_bb_table.R \\
        --pairs ${pairs} \\
        --mask ${mask_bed} \\
        --min-alt ${params.prefilter_min_alt} \\
        --min-af ${params.prefilter_min_af} \\
        --out-sites bb_sites.tsv \\
        --out-summary bb_pair_summary.tsv \\
        --out-hist error_hist.tsv
    """

    stub:
    """
    touch bb_sites.tsv bb_pair_summary.tsv error_hist.tsv
    """
}
