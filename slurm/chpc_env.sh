# TB bottleneck project — CHPC environment
#
#   source ~/TB_bottleneck/env.sh
#
# Sets every path used by docs/chpc_runbook.md. Safe to source repeatedly, from any
# cluster, and from inside a SLURM job script. Sets no modules: those differ per step,
# so load them yourself (see `tbmods` below for the usual ones).

# ---------------------------------------------------------------- core paths
export UNID=u6045188

# code + small durable things (backed up, ~50 GB quota)
export H=/uufs/chpc.utah.edu/common/home/${UNID}/TB_bottleneck

# bulk data (PURGED AFTER 60 DAYS — nothing irreplaceable here)
export S=/scratch/general/vast/${UNID}/TB_bottleneck

# mtb-call2 resources: symlinks to the group copy, with an input/ dir we own
export REAL=/uufs/chpc.utah.edu/common/home/walter-group2/tb/mtb-call2/resources
export MYRES=${H}/resources

# the reads manifest, relative to MYRES (mtb-call2 concatenates resources_dir + reads_list)
export MANIFEST=input/colangeli_bottleneck_manifest.tsv

# ------------------------------------------------------- container / nextflow caches
# Keep ~1 GB container images OUT of the home quota.
export APPTAINER_CACHEDIR=${S}/apptainer_cache
export SINGULARITY_CACHEDIR=${S}/apptainer_cache
export NXF_APPTAINER_CACHEDIR=${S}/apptainer_cache
export NXF_SINGULARITY_CACHEDIR=${S}/apptainer_cache
mkdir -p "${APPTAINER_CACHEDIR}" 2>/dev/null

# --------------------------------------------------------------------- scheduler
# notchpeak-shared-short: MaxSubmitPU 5, MaxJobsPU 2, MaxWall 8h   (downloads, bottleneck_prep)
# lonepeak            : MaxSubmitPU 1000, no job cap, MaxWall 3d   (mtb-call2)
export SBATCH_SHORT="--account=notchpeak-shared-short --partition=notchpeak-shared-short --qos=notchpeak-shared-short"
export SBATCH_LONG="--account=walter --partition=lonepeak --qos=lonepeak"

# ----------------------------------------------------------------- convenience
# usual module sets, by step
tbmods() {
  case "${1:-}" in
    sra)      module load sra-toolkit/3.4.1 ;;
    nf)       module load nextflow apptainer ;;
    *)        echo "usage: tbmods {sra|nf}" ;;
  esac
}

# where is everything up to?
tbstatus() {
  echo "cluster : $(hostname)"
  echo "sra     : $(find "$S/sra"  -name '*.sra' 2>/dev/null | wc -l) / 48 .sra files"
  echo "fastq   : $(ls "$S"/fastq/*.fastq.gz 2>/dev/null | wc -l) / 96 fastq.gz"
  echo "bams    : $(find "$S/mtb_results" -name '*_filtered.bam' 2>/dev/null | wc -l) / 48"
  echo "vcfs    : $(find "$S/mtb_results" -name '*_lofreq_unfilt.vcf.gz' 2>/dev/null | wc -l) / 48"
  echo "home    : $(du -sh "$HOME" 2>/dev/null | cut -f1) used"
  echo
  squeue -u "$UNID" 2>/dev/null
}

# stubs from an interrupted prefetch — a directory with only .tmp/.lock counts as "done"
# to a later prefetch run, so check files not directories
tbstubs() {
  find "$S/sra" \( -name '*.tmp' -o -name '*.lock' -o -name '*.prf' \) 2>/dev/null
}

echo "TB bottleneck env loaded — H=$H  S=$S  MYRES=$MYRES"
echo "  tbstatus   progress + queue      tbmods sra|nf   load modules"
echo "  \$SBATCH_SHORT / \$SBATCH_LONG    scheduler flags"
