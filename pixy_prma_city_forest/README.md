# PRMA city vs forest windowed FST (PIXY / Hudson)

Costus-style recipe: all-sites VCF → filter >80% missingness per habitat → PIXY FST/π/Dxy at 10 kb and 500 kb → genome-wide Hudson FST = Σnum/Σden → drop windows (<10 SNPs for FST; <10% callable for Dxy) → 99th-percentile FST outliers.

## Panel
- City (11): PRMA_01, 04, 11, 15, 17, 18, 31, 38, 39, 41, 43
- Forest (5): PRMA_10, 21, 30, 37, 45

## Software
- `module load bcftools/1.21`
- PIXY: `/hb/home/kuckele/.conda/envs/pixy` (2.2.4; no module on hb)
- `module load miniconda3/3.13` when needed

## Submit
```bash
bash /mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/pixy_prma_city_forest/scripts/submit_pipeline.sh
```
