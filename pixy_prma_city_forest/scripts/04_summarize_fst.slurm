#!/bin/bash
#SBATCH --partition=128x24
#SBATCH --account=128x24
#SBATCH --qos=normal
#SBATCH --job-name=pixy_sum
#SBATCH --output=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/pixy_prma_city_forest/logs/04_sum_%j.out
#SBATCH --error=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/pixy_prma_city_forest/logs/04_sum_%j.err
#SBATCH --time=04:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=kuckele@ucsc.edu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G

set -euo pipefail

module load miniconda3/3.13
PY=/hb/home/kuckele/.conda/envs/pixy/bin/python

BASE=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS
OUT=${BASE}/pixy_prma_city_forest

"${PY}" "${OUT}/scripts/04_summarize_fst.py" \
  --pixy-10kb-dir "${OUT}/pixy/10kb" \
  --pixy-500kb-dir "${OUT}/pixy/500kb" \
  --outdir "${OUT}/results"

echo "[$(date -Is)] Summarize done"
cat "${OUT}/results/genome_wide_fst_summary.txt"
