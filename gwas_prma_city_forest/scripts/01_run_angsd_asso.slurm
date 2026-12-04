#!/bin/bash
#SBATCH --job-name=prma_asso
#SBATCH --account=128x24
#SBATCH --qos=normal
#SBATCH --partition=128x24
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --array=1-31%6
#SBATCH --output=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/gwas_prma_city_forest/logs/01_asso_%A_%a.out
#SBATCH --error=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/gwas_prma_city_forest/logs/01_asso_%A_%a.err

set -euo pipefail

ROOT=/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS
GWAS=${ROOT}/gwas_prma_city_forest
REF=${ROOT}/genome/GCF_003957555.1_bCalAnn1_v1.p_genomic.fna
CHROM=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${GWAS}/chrom.list)

module load angsd/0.940

# Trait configs: name|yfile|doAsso_mode|extra
# doAsso 4 = latent genotype model (softcalls); 6 = dosage regression
# Binary habitat uses -yBin with doAsso 4
TRAIT_SPEC=${TRAIT_SPEC:-all}
PANEL=${PANEL:-full}   # full | noPRMA10

if [[ "${PANEL}" == "noPRMA10" ]]; then
  BAMLIST=${GWAS}/phenotypes/bamlist_prma15_noPRMA10.txt
  SUFFIX=_noPRMA10
else
  BAMLIST=${GWAS}/phenotypes/bamlist_prma16.txt
  SUFFIX=
fi

run_one () {
  local name="$1"
  local yarg="$2"   # -yQuant or -yBin
  local yfile="$3"
  local outdir=${GWAS}/results/${name}${SUFFIX}
  mkdir -p "${outdir}"
  local out=${outdir}/${CHROM}

  if [[ -s "${out}.lrt0.gz" || -s "${out}.lrt0" ]]; then
    echo "SKIP existing ${out}"
    return 0
  fi

  echo "RUN ${name} ${CHROM} panel=${PANEL} $(date -Is)"
  angsd -b "${BAMLIST}" \
    -ref "${REF}" \
    -r "${CHROM}:" \
    -nThreads ${SLURM_CPUS_PER_TASK} \
    -GL 1 \
    -doMajorMinor 1 \
    -doMaf 1 \
    -doPost 1 \
    -SNP_pval 1e-6 \
    -minMaf 0.05 \
    -minCount 3 \
    -minHigh 3 \
    -doAsso 4 \
    -Pvalue 1 \
    ${yarg} "${yfile}" \
    -out "${out}"

  echo "DONE ${name} ${CHROM} $(date -Is)"
}

P=${GWAS}/phenotypes

case "${TRAIT_SPEC}" in
  all)
    run_one PC1 -yQuant ${P}/yQuant_PC1${SUFFIX}.txt
    run_one type2 -yBin ${P}/yBin_type2${SUFFIX}.txt
    run_one tail_resid -yQuant ${P}/yQuant_tail_resid${SUFFIX}.txt
    run_one MR_masscorr -yQuant ${P}/yQuant_MR_masscorr${SUFFIX}.txt
    run_one Tb_resid -yQuant ${P}/yQuant_Tb_resid${SUFFIX}.txt
    run_one Tb_flex -yQuant ${P}/yQuant_Tb_flex${SUFFIX}.txt
    ;;
  PC1) run_one PC1 -yQuant ${P}/yQuant_PC1${SUFFIX}.txt ;;
  type2) run_one type2 -yBin ${P}/yBin_type2${SUFFIX}.txt ;;
  tail_resid) run_one tail_resid -yQuant ${P}/yQuant_tail_resid${SUFFIX}.txt ;;
  MR_masscorr) run_one MR_masscorr -yQuant ${P}/yQuant_MR_masscorr${SUFFIX}.txt ;;
  Tb_resid) run_one Tb_resid -yQuant ${P}/yQuant_Tb_resid${SUFFIX}.txt ;;
  Tb_flex) run_one Tb_flex -yQuant ${P}/yQuant_Tb_flex${SUFFIX}.txt ;;
  *) echo "Unknown TRAIT_SPEC=${TRAIT_SPEC}"; exit 1 ;;
esac
