# PRMA city–forest GEA / GWAS (ANGSD softcalls)

Plan: Project store `docs/prma-gwas-plan.md`.

## Design (locked)

- Softcalls: ANGSD `-GL 1 -doPost 1 -doAsso 4` (latent genotype model) from BAMs
- Panel: 16 PRMA including PRMA_10 (pixy BAM order); sensitivity drop PRMA_10
- Outcomes: PC1, type2 (city=1/forest=0), `tail_resid`, `MR_masscorr`, `Tb_resid`, **`Tb_flex`**
- `tail_resid = lm(tail_len ~ mass + sex + year)` on sequenced-only
- `Tb_resid = lm(Tb_mean ~ mass + sex + year)` on sequenced-only (n≈8)
- `Tb_flex` = residuals of per-bird OLS `Tb ~ trial_temp` slope (~ mass+sex+year); ≥2 trials; `scripts/prep_tb_flex.py`
- GEA: no covariates / no size residual
- Candidate ranks: top 1% and 0.1%; intersect PIXY `fst_10kb_outliers_q99.bed`
- Formal permutations (**1000** label shuffles, missingness-aware):
  - **Layer A:** FST q99 ∩ association tops
  - **Layer B:** GEA ∩ GWAS tops (`PC1`/`type2` × `tail_resid`/`Tb_resid`/`MR_masscorr`); also `PC1` ∩ `type2`
  - Engine: `03_dump_dosages.slurm` (correct 16-BAM Beagle GPs) → `04_permute_enrichment.py` (dosage `|r|`)
  - Primary-trait perms complete; Tb_flex association launched separately

**Note:** Existing `angsd_prma` Beagle GLs used a BAM list with GTCA_47 instead of PRMA_10 — do **not** reuse for this panel; association and dosage dumps use the correct BAM list.

## HPC

```bash
# from repo copy on scratch after rsync/scp
bash /mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/gwas_prma_city_forest/scripts/submit_pipeline.sh

# or permutations only (after association already done):
J4=$(sbatch --parsable scripts/03_dump_dosages.slurm)
sbatch --dependency=afterok:${J4} scripts/04_permute_enrichment.slurm
```

Paths must use `/mnt/beegfs/cluster/scratch/...` in Slurm (not `/hb/scratch`).
Outputs: `results/overlap_summary.tsv`; `results/permutations/layerA_fst_overlap_perms.tsv`, `layerB_gea_gwas_overlap_perms.tsv`.
