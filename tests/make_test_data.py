#!/usr/bin/env python3
"""
Builds a tiny synthetic test set for bottleneck_prep (no real data needed):

  ref.fa          30 kb random "NC_000962.3"
  <sample>.bam    ~100x paired reads with iSNVs at KNOWN frequencies (bwa + samtools),
                  plus random substitution errors at rate ERR, so the error
                  histogram and the calibrated floor have something to fit
  mask.bed.gz     one masked interval (stands in for PE/PPE)
  samplesheet.tsv, pairs.tsv

Truth (pos: donor AF -> recipient AF):
  P1  D1 -> R1   5000: 0.30 -> 1.00   (transmitted, fixed)
                10000: 0.10 -> 0.00   (lost; recipient has no alt reads)
                15000: 0.50 -> 0.40
                20000: 0.25 -> 0.00   (inside mask)
                25000: 0.00 -> 0.20   (recipient-only / de novo)
  P2  D2 -> R2   8000: 0.20 -> 0.20
Requires: bwa, samtools, bgzip on PATH.
"""
import os, random, subprocess, gzip

random.seed(1)
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(out, exist_ok=True)
CHROM, L = "NC_000962.3", 30000
ref = "".join(random.choice("ACGT") for _ in range(L))
alt_of = {"A": "G", "C": "T", "G": "A", "T": "C"}

truth = {
    "D1": {5000: 0.30, 10000: 0.10, 15000: 0.50, 20000: 0.25},
    "R1": {5000: 1.00, 15000: 0.40, 25000: 0.20},
    "D2": {8000: 0.20},
    "R2": {8000: 0.20},
}

with open(f"{out}/ref.fa", "w") as f:
    f.write(f">{CHROM}\n" + "\n".join(ref[i:i + 60] for i in range(0, L, 60)) + "\n")
subprocess.run(["samtools", "faidx", f"{out}/ref.fa"], check=True)
subprocess.run(["bwa", "index", f"{out}/ref.fa"], check=True, capture_output=True)

def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))

READ, FRAG, DEPTH = 150, 350, 100
ERR = 0.002                                # per-base substitution error

def add_errors(seq):
    return "".join(random.choice([b for b in "ACGT" if b != c]) if random.random() < ERR else c
                   for c in seq)
for sample, sites in truth.items():
    n_frag = DEPTH * L // (2 * READ)
    with open(f"{out}/{sample}_1.fq", "w") as r1, open(f"{out}/{sample}_2.fq", "w") as r2:
        for i in range(n_frag):
            s = random.randint(0, L - FRAG)
            frag = list(ref[s:s + FRAG])
            for pos, af in sites.items():          # pos is 1-based
                if s < pos <= s + FRAG and random.random() < af:
                    frag[pos - 1 - s] = alt_of[ref[pos - 1]]
            frag = "".join(frag)
            q = "I" * READ
            r1.write(f"@{sample}_{i}/1\n{add_errors(frag[:READ])}\n+\n{q}\n")
            r2.write(f"@{sample}_{i}/2\n{add_errors(revcomp(frag[-READ:]))}\n+\n{q}\n")
    bam = f"{out}/{sample}.bam"
    bwa = subprocess.run(["bwa", "mem", "-R", f"@RG\\tID:{sample}\\tSM:{sample}", f"{out}/ref.fa",
                          f"{out}/{sample}_1.fq", f"{out}/{sample}_2.fq"],
                         check=True, capture_output=True)
    subprocess.run(["samtools", "sort", "-o", bam, "-"], input=bwa.stdout, check=True)
    subprocess.run(["samtools", "index", bam], check=True)
    os.remove(f"{out}/{sample}_1.fq"); os.remove(f"{out}/{sample}_2.fq")


with gzip.open(f"{out}/mask.bed.gz", "wt") as f:
    f.write(f"{CHROM}\t19900\t20100\tfake_PPE\n")

with open(f"{out}/samplesheet.tsv", "w") as f:
    f.write("sample_id\tbam\n")
    for s in truth:
        f.write(f"{s}\t{out}/{s}.bam\n")

with open(f"{out}/pairs.tsv", "w") as f:
    f.write("pair_id\tcohort\tdonor_sample_id\trecipient_sample_id\n"
            "P1\ttest\tD1\tR1\nP2\ttest\tD2\tR2\n")
print("test data written to", out)
