#!/bin/bash
#SBATCH --partition=128x24
#SBATCH --account=128x24
#SBATCH --qos=normal
#SBATCH --job-name=pixy_filt
#SBATCH --output=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/pixy_prma_city_forest/logs/02_filt_%A_%a.out
#SBATCH --error=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/pixy_prma_city_forest/logs/02_filt_%A_%a.err
#SBATCH --time=2-00:00:00
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=kuckele@ucsc.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --array=1-31%6

set -euo pipefail

module load bcftools/1.21

BASE=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS
OUT=${BASE}/pixy_prma_city_forest
CHR_LIST=${OUT}/chroms/autosomes.txt
CITY=${OUT}/pops/city_samples.txt
FOREST=${OUT}/pops/forest_samples.txt
RAW_DIR=${OUT}/vcfs/raw
FILT_DIR=${OUT}/vcfs/filtered
TMP=${OUT}/logs/tmp_filt_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
THREADS=${SLURM_CPUS_PER_TASK}
MAX_MISS=0.8

mapfile -t CHRS < "${CHR_LIST}"
INDEX=$((SLURM_ARRAY_TASK_ID - 1))
CHR=${CHRS[$INDEX]:-}
if [[ -z "${CHR}" ]]; then
  echo "ERROR: no chromosome for array task ${SLURM_ARRAY_TASK_ID}"
  exit 1
fi

INVCF=${RAW_DIR}/${CHR}.allsites.vcf.gz
OUTVCF=${FILT_DIR}/${CHR}.allsites.filt.vcf.gz
mkdir -p "${TMP}"

echo "[$(date -Is)] Filtering ${CHR}: drop sites with F_MISSING>${MAX_MISS} in city OR forest"

if [[ ! -s "${INVCF}" ]]; then
  echo "ERROR: missing input ${INVCF}"
  exit 1
fi

bcftools view --threads "${THREADS}" -S "${CITY}" -Ou "${INVCF}" | \
  bcftools view --threads "${THREADS}" -e "F_MISSING > ${MAX_MISS}" -Ou | \
  bcftools query -f '%CHROM\t%POS\n' > "${TMP}/city_keep.tsv"

bcftools view --threads "${THREADS}" -S "${FOREST}" -Ou "${INVCF}" | \
  bcftools view --threads "${THREADS}" -e "F_MISSING > ${MAX_MISS}" -Ou | \
  bcftools query -f '%CHROM\t%POS\n' > "${TMP}/forest_keep.tsv"

awk '{print $1":"$2"\t"$1"\t"$2}' "${TMP}/city_keep.tsv" | sort -k1,1 > "${TMP}/city.keys"
awk '{print $1":"$2"\t"$1"\t"$2}' "${TMP}/forest_keep.tsv" | sort -k1,1 > "${TMP}/forest.keys"
join -t $'\t' -j 1 "${TMP}/city.keys" "${TMP}/forest.keys" \
  | awk -F'\t' '{print $2"\t"$3}' \
  | sort -k1,1 -k2,2n > "${TMP}/both_keep.tsv"

n_city=$(wc -l < "${TMP}/city_keep.tsv" | tr -d ' ')
n_forest=$(wc -l < "${TMP}/forest_keep.tsv" | tr -d ' ')
n_both=$(wc -l < "${TMP}/both_keep.tsv" | tr -d ' ')
echo "city_keep=${n_city} forest_keep=${n_forest} both=${n_both}"

if [[ "${n_both}" -eq 0 ]]; then
  echo "ERROR: zero sites retained for ${CHR}"
  exit 1
fi

bcftools view --threads "${THREADS}" -T "${TMP}/both_keep.tsv" -Oz -o "${OUTVCF}" "${INVCF}"
bcftools index --threads "${THREADS}" -f "${OUTVCF}"

rm -rf "${TMP}"
echo "[$(date -Is)] Wrote ${OUTVCF}"
