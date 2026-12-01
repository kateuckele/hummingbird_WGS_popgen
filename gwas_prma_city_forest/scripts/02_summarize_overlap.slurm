#!/bin/bash
#SBATCH --job-name=prma_asso_sum
#SBATCH --account=128x24
#SBATCH --qos=normal
#SBATCH --partition=128x24
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/gwas_prma_city_forest/logs/02_sum_%j.out
#SBATCH --error=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/gwas_prma_city_forest/logs/02_sum_%j.err

set -euo pipefail
ROOT=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS
GWAS=${ROOT}/gwas_prma_city_forest
module load miniconda3/3.13 2>/dev/null || true
python3 ${GWAS}/scripts/02_summarize_overlap.py \
  --gwas-root ${GWAS} \
  --fst-bed ${ROOT}/pixy_prma_city_forest/results/fst_10kb_outliers_q99.bed
