#!/bin/bash
#SBATCH --job-name=prma_perm
#SBATCH --account=128x24
#SBATCH --qos=normal
#SBATCH --partition=128x24
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/gwas_prma_city_forest/logs/04_perm_%j.out
#SBATCH --error=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/gwas_prma_city_forest/logs/04_perm_%j.err

set -euo pipefail

ROOT=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS
GWAS=${ROOT}/gwas_prma_city_forest
FST=${ROOT}/pixy_prma_city_forest/results/fst_10kb_outliers_q99.bed

# Prefer conda numpy if module python is bare
export PATH=/hb/home/kuckele/.conda/envs/ancestry_hmm/bin:$PATH

cd "${GWAS}"
python3 scripts/04_permute_enrichment.py \
  --gwas-root "${GWAS}" \
  --fst-bed "${FST}" \
  --n-perm 1000 \
  --seed 20261201
