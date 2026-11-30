#!/bin/bash
#SBATCH --partition=128x24
#SBATCH --account=128x24
#SBATCH --qos=normal
#SBATCH --job-name=pixy_run
#SBATCH --output=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/pixy_prma_city_forest/logs/03_pixy_%A_%a.out
#SBATCH --error=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/pixy_prma_city_forest/logs/03_pixy_%A_%a.err
#SBATCH --time=2-00:00:00
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=kuckele@ucsc.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --array=1-31%6

set -euo pipefail

module load miniconda3/3.13
# Prefer direct binary to avoid conda activate side effects in batch
PIXY=/hb/home/kuckele/.conda/envs/pixy/bin/pixy
# tabix/bgzip via bcftools module (htslib)
module load bcftools/1.21

BASE=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS
OUT=${BASE}/pixy_prma_city_forest
CHR_LIST=${OUT}/chroms/autosomes.txt
POPS=${OUT}/pops/city_forest_pops.txt
FILT_DIR=${OUT}/vcfs/filtered
THREADS=${SLURM_CPUS_PER_TASK}

mapfile -t CHRS < "${CHR_LIST}"
INDEX=$((SLURM_ARRAY_TASK_ID - 1))
CHR=${CHRS[$INDEX]:-}
if [[ -z "${CHR}" ]]; then
  echo "ERROR: no chromosome for array task ${SLURM_ARRAY_TASK_ID}"
  exit 1
fi

VCF=${FILT_DIR}/${CHR}.allsites.filt.vcf.gz
if [[ ! -s "${VCF}" || ! -s "${VCF}.csi" && ! -s "${VCF}.tbi" ]]; then
  # pixy/tabix often wants .tbi; create tbi if only csi present
  if [[ -s "${VCF}" && ! -s "${VCF}.tbi" ]]; then
    echo "Creating tabix .tbi for ${VCF}"
    tabix -f -p vcf "${VCF}" || bcftools index -t -f "${VCF}"
  fi
fi

if [[ ! -s "${VCF}" ]]; then
  echo "ERROR: missing filtered VCF ${VCF}"
  exit 1
fi
if [[ ! -s "${VCF}.tbi" ]]; then
  echo "Ensuring .tbi index..."
  bcftools index -t -f "${VCF}"
fi

echo "[$(date -Is)] PIXY on ${CHR}"
echo "Using: $(${PIXY} --version 2>&1 | tr '\n' ' ')"

for WS in 10000 500000; do
  if [[ "${WS}" -eq 10000 ]]; then
    ODIR=${OUT}/pixy/10kb
    PREF=${CHR}_10kb
  else
    ODIR=${OUT}/pixy/500kb
    PREF=${CHR}_500kb
  fi
  mkdir -p "${ODIR}"
  echo "[$(date -Is)] window_size=${WS} -> ${ODIR}/${PREF}_*"
  "${PIXY}" \
    --stats pi dxy fst \
    --vcf "${VCF}" \
    --populations "${POPS}" \
    --window_size "${WS}" \
    --chromosomes "${CHR}" \
    --n_cores "${THREADS}" \
    --output_folder "${ODIR}" \
    --output_prefix "${PREF}" \
    --fst_type hudson \
    --fst_components \
    --chunk_size 100000
done

echo "[$(date -Is)] Finished PIXY ${CHR}"
