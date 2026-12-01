# Moving to MycoSpike

Install MycoSpike in the analysis environment and confirm it with `mycospike --version`.
Use the repository root (the directory containing `runbook.sh` and `scripts/`)
for `--pipeline-dir`, not the `scripts/` directory. PBS examples use the same
installed executable, after activating the environment.

The new defaults are:

| Purpose | MycoSpike location |
| --- | --- |
| Project configuration | `WORKDIR/mycospike_config.sh` (`MYCOSPIKE_CONFIG`) |
| Permutation plan | `WORKDIR/input/mycospike/mycospike_permutation_plan.tsv` |
| Background state | `WORKDIR/temp/mycospike_background/` |
| Sample runs | `WORKDIR/temp/mycospike_permutation/` |
| Summary tables | `WORKDIR/result/mycospike_*.tsv` |
| Figure bundle | `WORKDIR/figure_data/` |

Start new analyses in a new work directory. Installing MycoSpike does not move
previous results or remove the former distribution. For an active 0.3.x run,
finish it using its original executable, config and code snapshot. Do not bulk
rename old outputs or completion markers: some reuse checks depend on the
recorded input paths and provenance. Preserve old summary and plotting bundles
with their matching code.
