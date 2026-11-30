#!/bin/bash
#SBATCH --partition=128x24
#SBATCH --account=128x24
#SBATCH --qos=normal
#SBATCH --job-name=pixy_call
#SBATCH --output=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/pixy_prma_city_forest/logs/01_call_%A_%a.out
#SBATCH --error=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/pixy_prma_city_forest/logs/01_call_%A_%a.err
#SBATCH --time=7-00:00:00
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=kuckele@ucsc.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --array=1-31%3

set -euo pipefail

module load bcftools/1.21

BASE=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS
OUT=${BASE}/pixy_prma_city_forest
REF=${BASE}/genome/GCF_003957555.1_bCalAnn1_v1.p_genomic.fna
BAM_LIST=${OUT}/bam_lists/prma_city_forest.marked_bams.filelist
CHR_LIST=${OUT}/chroms/autosomes.txt
RAW_DIR=${OUT}/vcfs/raw
THREADS=${SLURM_CPUS_PER_TASK}

mapfile -t CHRS < "${CHR_LIST}"
INDEX=$((SLURM_ARRAY_TASK_ID - 1))
CHR=${CHRS[$INDEX]:-}
if [[ -z "${CHR}" ]]; then
  echo "ERROR: no chromosome for array task ${SLURM_ARRAY_TASK_ID}"
  exit 1
fi

OUTVCF=${RAW_DIR}/${CHR}.allsites.vcf.gz

echo "[$(date -Is)] Calling all-sites VCF for ${CHR}"
echo "BAM list: ${BAM_LIST} (N=$(grep -cve '^[[:space:]]*$' "${BAM_LIST}"))"
echo "Threads: ${THREADS}"
echo "Output: ${OUTVCF}"

# All-sites: do NOT use --variants-only (required for PIXY).
# Match existing pipeline mpileup base filters (-Q 20, -d 5000, skip-indels).
bcftools mpileup \
  -b "${BAM_LIST}" \
  -r "${CHR}" \
  -f "${REF}" \
  --threads "${THREADS}" \
  -d 5000 \
  -Q 20 \
  -a AD,DP,SP,INFO/ADF,INFO/ADR \
  --skip-indels \
  -Ou | \
bcftools call \
  --threads "${THREADS}" \
  -m \
  --skip-variants indels \
  -A \
  -a FORMAT/GQ \
  -Oz \
  -o "${OUTVCF}"

bcftools index --threads "${THREADS}" -f "${OUTVCF}"

echo "[$(date -Is)] Finished ${CHR}"
nsites=$(bcftools index -n "${OUTVCF}" 2>/dev/null || echo NA)
echo "Sites (index -n): ${nsites}"
