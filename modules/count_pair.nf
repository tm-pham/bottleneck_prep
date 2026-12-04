process COUNT_PAIR {

    // Per pair: one whole-genome pileup of both BAMs with bcftools mpileup.
    // No variant caller. scan_pileup.sh keeps every position where either host
    // has a minor allele above a permissive pre-filter, and tabulates the error
    // histogram (depth x minor-allele count) over all unmasked positions, which
    // is what the calling floor is calibrated from in R.

    tag "${pair_id}"
    label 'bcftools'
    publishDir { "${params.outdir}/pairs/${pair_id}" }, mode: 'copy'

    input:
    tuple val(pair_id), val(donor_id), val(recipient_id),
          path(donor_bam), path(donor_bai),
          path(recipient_bam), path(recipient_bai)
    path reference
    path reference_fai
    path mask_bed

    output:
    tuple val(pair_id),
          path("${pair_id}.counts.tsv"),
          path("${pair_id}.minor_hist.tsv"), emit: tables

    script:
    """
    set -o pipefail

    # Allele counts at every covered position in BOTH samples.
    #    Column order is fixed by BAM order: donor first, recipient second.
    #    -B: no BAQ (raw base qualities, as for iSNV frequency estimation)
    #    -I: skip indels; -d: no practical depth cap
    #    --ff: the htslib default is UNMAP,SECONDARY,QCFAIL,DUP, which counts
    #    SUPPLEMENTARY reads. A supplementary alignment is one piece of a split
    #    read, so it places sequence from elsewhere at this position and can
    #    manufacture a minor allele. Garcia-Marin 2026 excludes them as a
    #    stricter criterion for non-fixed calls; MAPQ 30 removes many but not all.
    bcftools mpileup \\
        -f ${reference} \\
        --ignore-RG -B -I \\
        --ff UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY \\
        -q ${params.min_mapq} -Q ${params.min_baseq} \\
        -d ${params.max_depth} \\
        -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR \\
        -Ou ${donor_bam} ${recipient_bam} \\
      | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%AD\\t%ADF\\t%ADR]\\n' \\
      | scan_pileup.sh ${pair_id} ${donor_id} ${recipient_id} ${mask_bed} \\
            ${params.prefilter_min_alt} ${params.prefilter_min_af} \\
            ${pair_id}.counts.tsv ${pair_id}.minor_hist.tsv
    """

    stub:
    """
    touch ${pair_id}.counts.tsv ${pair_id}.minor_hist.tsv
    """
}
