#!/bin/bash
#SBATCH --job-name=prma_dose
#SBATCH --account=128x24
#SBATCH --qos=normal
#SBATCH --partition=128x24
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --array=1-31%8
#SBATCH --output=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/gwas_prma_city_forest/logs/03_dose_%A_%a.out
#SBATCH --error=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/gwas_prma_city_forest/logs/03_dose_%A_%a.err

# Dump Beagle GPs from the correct 16-PRMA BAM list (same SNP filters as -doAsso).
# Old angsd_prma Beagle is NOT reused (wrong terminal sample).

set -euo pipefail

ROOT=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS
GWAS=${ROOT}/gwas_prma_city_forest
REF=${ROOT}/genome/GCF_003957555.1_bCalAnn1_v1.p_genomic.fna
CHROM=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${GWAS}/chrom.list)
BAMLIST=${GWAS}/phenotypes/bamlist_prma16.txt
OUTDIR=${GWAS}/dosages
mkdir -p "${OUTDIR}"

module load angsd/0.940

OUT=${OUTDIR}/${CHROM}
# Require non-empty beagle (prior run left 0-byte stubs when -minCount lacked -doCounts)
if [[ -s "${OUT}.beagle.gz" ]]; then
  echo "SKIP existing ${OUT}.beagle.gz"
  exit 0
fi
rm -f "${OUT}.beagle.gz" "${OUT}.mafs.gz" "${OUT}.arg"

echo "DUMP dosages/GPs ${CHROM} $(date -Is)"
# Note: -minCount/-minHigh are registered only with -doAsso; without it angsd
# exits as "unknown" and leaves empty .beagle.gz stubs. Match GWAS SNP discovery
# with -SNP_pval/-minMaf; softcall filters applied at association time separately.
angsd -b "${BAMLIST}" \
  -ref "${REF}" \
  -r "${CHROM}:" \
  -nThreads ${SLURM_CPUS_PER_TASK} \
  -GL 1 \
  -doMajorMinor 1 \
  -doMaf 1 \
  -doPost 1 \
  -doGlf 2 \
  -SNP_pval 1e-6 \
  -minMaf 0.05 \
  -out "${OUT}"

# angsd can exit 0 after writing empty stubs on bad args — fail loudly
if [[ ! -s "${OUT}.beagle.gz" ]]; then
  echo "ERROR: empty ${OUT}.beagle.gz" >&2
  exit 1
fi

echo "DONE ${CHROM} $(date -Is) size=$(stat -c%s ${OUT}.beagle.gz)"
