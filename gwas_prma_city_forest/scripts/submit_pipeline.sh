#!/bin/bash
set -euo pipefail
ROOT=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS
GWAS=${ROOT}/gwas_prma_city_forest
mkdir -p ${GWAS}/logs ${GWAS}/results

cd ${GWAS}

# Primary panel (all 16)
J1=$(sbatch --parsable --export=ALL,PANEL=full,TRAIT_SPEC=all ${GWAS}/scripts/01_run_angsd_asso.slurm)
echo "submitted full panel asso array job ${J1}"

# Sensitivity without PRMA_10
J2=$(sbatch --parsable --export=ALL,PANEL=noPRMA10,TRAIT_SPEC=all ${GWAS}/scripts/01_run_angsd_asso.slurm)
echo "submitted noPRMA10 asso array job ${J2}"

# Summarize after both arrays complete
J3=$(sbatch --parsable --dependency=afterok:${J1}:${J2} ${GWAS}/scripts/02_summarize_overlap.slurm)
echo "submitted summarize job ${J3} afterok:${J1}:${J2}"

# Dosage dump (correct 16-BAM list) + 1000 label permutations (Layers A+B)
J4=$(sbatch --parsable ${GWAS}/scripts/03_dump_dosages.slurm)
echo "submitted dosage dump array ${J4}"
J5=$(sbatch --parsable --dependency=afterok:${J4} ${GWAS}/scripts/04_permute_enrichment.slurm)
echo "submitted permutation job ${J5} afterok:${J4}"
