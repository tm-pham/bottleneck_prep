#!/usr/bin/env python3
"""
Fix bottleneck_prep/bin/build_bb_table.R: read a BED mask with ANY number of columns.

    python3 fix_bed_read.py /path/to/bottleneck_prep/bin/build_bb_table.R

The shipped code reads the PE/PPE mask with exactly three col.names:

    bed <- read.delim(gzfile(mask_path), header = FALSE,
                      colClasses = c("character", "integer", "integer"),
                      col.names = c("chrom", "start", "end"), comment.char = "#")[, 1:3]

read.delim errors with "more columns than column names" when the file has more
fields than names given -- the `[, 1:3]` subset comes too late to help. The real
H37Rv_ppe.bed.gz from mtb-call2 has FOUR columns (the fourth is the gene/region
name, e.g. "IG18_Rv0018c-Rv0019c"), so the pipeline fails at BUILD_BB_TABLE on any
real mask. It passed on synthetic test data because that mask had three columns.

Fix: let read.delim infer the column count, then take the first three and name them.
BED is chrom/start/end in columns 1-3 by definition, so extra columns are ignorable.

Idempotent; writes a .bak first.
"""

import shutil
import sys

OLD = '''bed <- read.delim(gzfile(mask_path), header = FALSE, colClasses = c("character", "integer", "integer"),
                  col.names = c("chrom", "start", "end"), comment.char = "#")[, 1:3]'''

NEW = '''# BED is chrom/start/end in columns 1-3; a BED may carry further columns (the
# mtb-call2 PE/PPE mask has a 4th naming the region). Let read.delim infer the
# width, then keep and name the first three -- passing col.names of length 3 to a
# wider file is an error ("more columns than column names"), not a truncation.
bed <- read.delim(gzfile(mask_path), header = FALSE, comment.char = "#",
                  stringsAsFactors = FALSE)[, 1:3]
names(bed) <- c("chrom", "start", "end")
bed$start <- as.integer(bed$start)
bed$end   <- as.integer(bed$end)'''


def main(path):
    s = open(path).read()
    if "a BED may carry further columns" in s:
        print("already patched")
        return 0
    if OLD not in s:
        print("ERROR: expected block not found — file may already differ from the "
              "shipped version. Patch by hand.", file=sys.stderr)
        return 1
    shutil.copy(path, path + ".bak")
    open(path, "w").write(s.replace(OLD, NEW, 1))
    print(f"patched {path} (backup at {path}.bak)")
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1]))
