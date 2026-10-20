#!/usr/bin/env python3
"""
Prepare ksw9/mtb-call2's main.nf for a variant_calling run on CHPC.

    python3 patch_mtbcall2.py /path/to/mtb-call2/main.nf

Idempotent: safe to run twice, and safe to run after `git pull`.
Writes main.nf.bak alongside before changing anything.

Three changes:

1. ENABLE BAM PUBLISHING (uncomment `bam_files` in the `publish:` block and in
   `output {}`). mtb-call2 discards BAMs by default; bottleneck_prep needs them to
   re-count alleles at sites where no variant was called.

2. DISABLE the eight prep_resources outputs (fasta, fasta_index, gff, bwa_index,
   bowtie_index, gatk_dict, snpeff, kraken_db) in BOTH the `publish:` block and
   `output {}`. They declare ABSOLUTE paths under params.resources_dir, and Nextflow
   25.04 rejects those:

       Invalid path '.../resources/refs' for workflow output 'fasta'
        -- it must be a relative path

   They belong to the prep_resources workflow, which the variant_calling profile
   disables, so removing them costs nothing for this run. Do NOT use this patch if
   you actually want to run prep_resources.

3. ADD the `nextflow.preview.output = true` feature flag after `nextflow.enable.dsl=2`.
   mtb-call2 uses the workflow output definition, which is still a preview feature.
   The flag must be in the SCRIPT -- Nextflow ignores it in nextflow.config.

Version note: this pipeline needs Nextflow 25.04.x. 24.10 cannot parse the `publish:`
block at all; 26.x changed the output DSL again.
"""

import re
import shutil
import sys

PREP = ["fasta", "fasta_index", "gff", "bwa_index",
        "bowtie_index", "gatk_dict", "snpeff", "kraken_db"]


def main(path):
    src = open(path).read()
    orig = src
    report = []

    # --- 3. feature flag ---------------------------------------------------
    if "nextflow.preview.output" not in src:
        src = src.replace("nextflow.enable.dsl=2",
                          "nextflow.enable.dsl=2\nnextflow.preview.output = true", 1)
        report.append("added nextflow.preview.output flag")
    else:
        report.append("feature flag already present")

    # --- 1. bam_files: uncomment ------------------------------------------
    n = 0
    if "  //bam_files = params.variant_calling" in src:
        src = src.replace("  //bam_files = params.variant_calling",
                          "  bam_files = params.variant_calling", 1)
        n += 1
    block_off = ('  //bam_files {\n'
                 '  //  path { out -> "results/${out[1]}/${out[0]}/bams" }\n'
                 '  //}')
    block_on = ('  bam_files {\n'
                '    path { out -> "results/${out[1]}/${out[0]}/bams" }\n'
                '  }')
    if block_off in src:
        src = src.replace(block_off, block_on, 1)
        n += 1
    report.append(f"bam publishing: {n} of 2 spots changed "
                  f"({'already on' if n == 0 else 'now enabled'})")

    # --- 2. prep_resources outputs: comment out ---------------------------
    n_pub = 0
    for nm in PREP:
        pat = re.compile(r'^(  %s = params\.prep_resources .*)$' % re.escape(nm), re.M)
        src, k = pat.subn(r'  //\1', src)
        n_pub += k

    n_out = 0
    for nm in PREP:
        pat = re.compile(r'^  %s \{\n(    path [^\n]*\n)  \}\n' % re.escape(nm), re.M)

        def rep(m, nm=nm):
            return "  //%s {\n  //%s  //}\n" % (nm, m.group(1).replace("    path", "  path", 1))

        src, k = pat.subn(rep, src)
        n_out += k
    report.append(f"prep_resources outputs disabled: {n_pub} publish lines, "
                  f"{n_out} output blocks")

    if src == orig:
        print("no changes needed — main.nf is already patched")
        return 0

    shutil.copy(path, path + ".bak")
    open(path, "w").write(src)

    print("patched", path, "(backup at %s.bak)" % path)
    for r in report:
        print("  -", r)

    print("\nverify:")
    print("  grep -n 'bam_files' %s          # no leading // on any line" % path)
    print("  grep -n 'preview.output' %s" % path)
    print("  grep -c 'params.resources_dir' %s   # all remaining should be commented" % path)
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1]))
