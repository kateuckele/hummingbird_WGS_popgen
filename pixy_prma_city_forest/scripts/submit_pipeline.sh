#!/bin/bash
# Submit Costus-style PIXY pipeline with dependencies.
set -euo pipefail

OUT=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/pixy_prma_city_forest
SCR=${OUT}/scripts
cd "${SCR}"

echo "Dry-check: chroms=$(wc -l < ${OUT}/chroms/autosomes.txt) bams=$(wc -l < ${OUT}/bam_lists/prma_city_forest.marked_bams.filelist)"
test -x /hb/home/kuckele/.conda/envs/pixy/bin/pixy
module load bcftools/1.21
bcftools --version | head -1
/hb/home/kuckele/.conda/envs/pixy/bin/pixy --version | tr '\n' ' '; echo

CALL_ID=$(sbatch --parsable "${SCR}/01_call_allsites.slurm")
echo "Submitted call: ${CALL_ID}"

FILT_ID=$(sbatch --parsable --dependency=afterok:${CALL_ID} "${SCR}/02_filter_missing.slurm")
echo "Submitted filter (afterok:${CALL_ID}): ${FILT_ID}"

PIXY_ID=$(sbatch --parsable --dependency=afterok:${FILT_ID} "${SCR}/03_run_pixy.slurm")
echo "Submitted pixy (afterok:${FILT_ID}): ${PIXY_ID}"

SUM_ID=$(sbatch --parsable --dependency=afterok:${PIXY_ID} "${SCR}/04_summarize_fst.slurm")
echo "Submitted summarize (afterok:${PIXY_ID}): ${SUM_ID}"

echo "JOB_IDS call=${CALL_ID} filter=${FILT_ID} pixy=${PIXY_ID} summarize=${SUM_ID}"
