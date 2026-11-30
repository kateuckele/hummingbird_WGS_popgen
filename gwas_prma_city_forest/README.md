# PRMA city–forest GEA / GWAS (ANGSD softcalls)

Plan: Project store `docs/prma-gwas-plan.md`.

## Design (locked)

- Softcalls: ANGSD `-GL 1 -doPost 1 -doAsso 4` (latent genotype model) from BAMs
- Panel: 16 PRMA including PRMA_10 (pixy BAM order); sensitivity drop PRMA_10
- Outcomes: PC1, type2 (city=1/forest=0), `tail_resid`, `MR_masscorr`, `Tb_resid`
- `tail_resid = lm(tail_len ~ mass + sex + year)` on sequenced-only
- `Tb_resid = lm(Tb_mean ~ mass + sex + year)` on sequenced-only (n≈8)
- GEA: no covariates / no size residual
- Candidate ranks: top 1% and 0.1%; intersect PIXY `fst_10kb_outliers_q99.bed`

**Note:** Existing `angsd_prma` Beagle GLs used a BAM list with GTCA_47 instead of PRMA_10 — do **not** reuse for this panel; association is re-run from the correct BAM list.

## HPC

```bash
# from repo copy on scratch after rsync/scp
bash /mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/gwas_prma_city_forest/scripts/submit_pipeline.sh
```

Paths must use `/mnt/beegfs/cluster/scratch/...` in Slurm (not `/hb/scratch`).
