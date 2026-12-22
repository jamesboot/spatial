# spatial

Example scripts for spatial transcriptomics. Copy one into a project and change the paths at the top.

| Folder | What it covers | Start with |
|---|---|---|
| `cosmx/` | CosMx: QC, clustering and cell types, in R or squidpy | its README, then `CosMx_QC.R` or `squidpy.ipynb` |
| `geomx/` | GeoMx: FASTQ to counts, then normalisation and analysis | its README |
| `spaceranger/` | Visium: Space Ranger jobs | `spaceranger_count_single.sh` |
| `card/`, `rctd/` | Visium: cell type deconvolution. RCTD uses the output of CARD | `CARD.R` |
| `cellchat/` | Visium: cell communication with a CellPhoneDB-based database | `cellChatDB.R`, then `cellChat.R` |
| `ficture/` | CosMx: FICTURE factor analysis | `format1.sh`, then `ficture1.sh` |

Clear notebook outputs before committing, to keep this repo small.

## Running the QMUL scripts

The 8 scripts below were written for QMUL's HPC (Apocrita), which used the SGE scheduler. Their SGE headers have been removed, and the settings they asked for are in the table. Module names and `/data/...` paths are still QMUL's, so change those before running.

Some scripts read variables that SGE used to set. Without them they will fail or do the wrong thing, so set the ones listed for that script:

| Variable | Meaning |
|---|---|
| `NSLOTS` | number of cores |
| `SGE_TASK_ID` | which sample (line of the input list) to run |

To run one on a SLURM cluster without editing it:

```bash
sbatch --partition=ncpu --cpus-per-task=16 --mem=128G --time=24:00:00 --array=1-4 \
  --wrap 'export NSLOTS=$SLURM_CPUS_PER_TASK SGE_TASK_ID=$SLURM_ARRAY_TASK_ID; bash spaceranger/spaceranger_count_multi.sh'
```

Memory is the total for the job: SGE asked for it per core, SLURM's `--mem` does not. A time of 240 hours was a ceiling, not an estimate. Array sizes match the original project, so change them to your number of samples.

| Script | Cores | Total memory | Time limit | Array | Needs |
|---|---|---|---|---|---|
| ficture/ficture1.sh | 4 | 32G | 240:00:00 | - | `NSLOTS` |
| ficture/format1.sh | 1 | 8G | 240:00:00 | - | - |
| geomx/GeoMx-NGS-Pipeline.sh | 4 | 128G | 240:00:00 | - | - |
| geomx/GeoMx_countMat_sub.sh | 1 | 8G | 24:00:00 | - | - |
| geomx/rename-fastqs.sh | 1 | 1G | 01:00:00 | - | - |
| spaceranger/spaceranger_count_multi.sh | 16 | 128G (high-memory queue) | 48:00:00 | 1-4 | `NSLOTS`, `SGE_TASK_ID` |
| spaceranger/spaceranger_count_single.sh | 4 | 32G | 24:00:00 | - | - |
| spaceranger/spaceranger_mkfastq.sh | 4 | 40G | 40:00:00 | - | - |
