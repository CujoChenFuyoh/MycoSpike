# MycoSpike fungal spike-in workflow

[English](README.md) | [Chinese](README.zh-CN.md)

Version `0.4.0`. Release notes: [CHANGELOG.md](CHANGELOG.md).

MycoSpike evaluates target-gene recovery across metagenomic backgrounds, target read
fractions, sequencing depths and random seeds. It generates audited paired-end
reads, assembles contigs, measures gene and genome coverage, and collects inputs
for summary and alignment-block figures.

## Start here

| Task | Guide |
| --- | --- |
| First run and minimal commands | [Quick start (Chinese)](docs/QUICKSTART.zh-CN.md) |
| Environment, manifest, genome download and plan | [Installation and inputs (Chinese)](docs/INSTALL.zh-CN.md) |
| Stage inputs, outputs and metric definitions | [Workflow reference](docs/WORKFLOW.md) |
| Interactive pilot from inputs through figures | [Step-by-step runbook (Chinese comments)](runbook.sh) |
| Figure inputs, native R and Windows R in WSL | [Figure guide](RUNBOOK_FIGURES_README.txt) |
| Ordinary PBS and PBS arrays | [Scheduler examples](pbs_example/README.md) |
| Step5 outputs, installed-core selection and resume | [Whole-genome coverage guide (Chinese)](docs/STEP5_GENOME_COVERAGE.zh-CN.md) |
| Failed runs, old outputs and provenance | [Troubleshooting (Chinese)](docs/TROUBLESHOOTING.zh-CN.md) |
| Repository cleanup and pending improvements | [Review checklist (Chinese)](docs/REVIEW_CHECKLIST.zh-CN.md) |

## One analysis entry point

### Download and install

Run these commands in Linux, Ubuntu or WSL Bash, using your prepared analysis
environment. `pip` installs MycoSpike code; the bioinformatics tools are supplied by
the active environment.

```bash
conda activate fungamr_meta
git clone https://github.com/CujoChenFuyoh/MycoSpike.git
cd MycoSpike
python -m pip install .
mycospike --version
```

For an existing clone, enter that directory instead of cloning it again. The
installation should report `mycospike 0.4.0` or a later version.

### Configure a new project

Keep code and analysis data in separate directories. From the cloned repository:

```bash
export CODE="$PWD"
export WD="$HOME/SpikeIN"
mycospike init --workdir "$WD" --pipeline-dir "$CODE"
export MYCOSPIKE_CONFIG="$WD/mycospike_config.sh"
mycospike doctor
```

`init` creates one configuration and preserves existing files. Review the paths
in `$WD/mycospike_config.sh`. `doctor` checks tools and reports inputs that still need
to be prepared. Follow the input guide or runbook to create the manifest,
download reference genomes, and generate the permutation and background plans.

For an existing project, keep its configuration and set `MYCOSPIKE_CONFIG` to that
file; skip `init`. `mycospike stepN` uses the configuration's `PIPELINE_DIR`. Updating
the installed package does not replace a previously exported code snapshot.
To use the installed core, set `PIPELINE_DIR` to the absolute directory printed
by `mycospike path`; to use this checkout, retain the repository directory.

MycoSpike uses new work paths and metadata names. For older work directories,
see [Migrating from 0.3.x](docs/MIGRATION.md) before trying to resume.

### Run the analysis

After preparing the plans and references, test two original task IDs:

```bash
mycospike step1 -t 4 -m 4 --jobs 1
mycospike step2 1-2 -t 1 -m 4 --jobs 1
mycospike step3 1-2 -t 4 -m 16 --jobs 1
mycospike step4 1-2 -t 4 --jobs 1
mycospike step5 1-2 -t 4 --jobs 1
```

Step3 includes fastp QC, metaSPAdes and contig-to-gene mapping. Step4 maps mixed
metagenome QC reads and retained synthetic target-only reads to the target gene,
retaining independent BAM, PAF, depth and raw/Q20 base-count evidence. Step5 maps
both read populations independently to the whole target genome, with separate
outputs and resume checks.

Task selection uses the plan's original `run_index`, not the random seed or text
line number. Omitting the ID range selects all IDs present in the plan.
Use `--dry-run` to inspect selection. Complete compatible outputs are reused;
use `--force` only when a selected stage needs an intentional rebuild.

`mycospike stepN` executes within the current allocation. `--jobs` controls concurrent
samples; `-t` is forwarded to tools within each sample, and `-m` controls supported
application memory settings. These options do not request scheduler resources
or impose a global CPU cap. Mapping and sorting can run simultaneously, so allow
CPU capacity beyond `-t` multiplied by `--jobs` for Steps4/5.

On an HPC, put these commands inside a site-specific PBS or Slurm script and run
heavy analysis on compute nodes. `bash scripts/mycospike_submit.sh ...` is the source-checkout
compatibility entry; it uses the same local runner and never calls `qsub`.
Scheduler templates are kept in `pbs_example/`.

## Choose the outputs you need

- **Assembly recovery:** Steps1-3, followed by contig mapping collection.
- **Read and contig comparison:** add Step4 and retain its PAF/depth outputs.
- **Alignment/site figures:** Step3 and Step4 provide the three gene-alignment
  sources; the unified figure bundle also includes Step5 genome summaries/windows.
- **Whole-genome audit:** Step5 compares synthetic and mixed-QC read coverage in
  separate `target_readmap/` and `mixed_readmap/` directories.
- **Optional analyses:** Kraken2 classification and VAMB binning (`step3b`).
  Step5 coverage windows are genomic intervals, distinct from VAMB bins.

For a complete figure-data bundle, retain synthetic target-only reads through
Step4 and complete the requested Step5 outputs. Collect the results with:

```bash
mycospike collect \
    --wd "$WD" --gene "$WD/ref/CYP51A_wt.fasta"
```

Download the complete `figure_data/` directory and use the repository's R scripts
to render figures locally. Collection reuses existing mapping; it does not run
R. Once the portable bundle has been verified and backed up, plotting no longer
requires the original FASTQ, BAM or contig FASTA files.

## Data layout and interpretation

A project contains `mycospike_config.sh`, `input/mycospike/`, `ref/`, background reads,
per-run directories under `temp/mycospike_permutation/`, `result/`, `figure_data/`,
`figure_output/` and `logs/`. Background locations can be set in the configuration.

The supported abundance mode is `read_fraction`. Pair-count, fastp-input and
mix-generation checks maintain consistency across stages. PE150 design coverage
uses target read pairs multiplied by 300 bp, divided by target genome length.
Observed coverage comes from the corresponding read population's mapping.

Gene recovery and reference-site coverage measure sequence recovery and site
assessability. Step3's empty VCF and `VarN=0` are legacy placeholders for an
unperformed variant analysis. Base-level evidence supports downstream allele
review; catalogue annotation and validated call criteria remain separate steps.

Individual summary collectors can merge an available subset but may stop if a
whole branch has no results. The unified figure-data collector is strict by
default. To collect what's available while jobs are pending or after migrating
an incomplete dataset, use:

```bash
mycospike collect \
    --wd "$WD" --gene "$WD/ref/CYP51A_wt.fasta" --allow-partial
```

The partial collector reads per-run Step3–5 outputs from the selected plan. It
writes `figure_data_partial/`, leaving `result/`, `figure_data/` and the source
files unchanged. `collection_status.tsv` inventories all inspected inputs;
`missing_results.tsv` and `collection.log` list missing, empty and invalid
files by run. `summaries/` contains only available rows, and `runs/` contains
the corresponding portable mapping and evidence files. `PARTIAL.json` records
counts; an exit status of zero means the audit export was written, not that
every analysis is complete. This mode does not produce a `COMPLETE.json` or a
full-cohort plot manifest. Rerun without `--allow-partial` to create the
standard R plotting bundle once missing results are restored.

Missing results are never filled with zero. An observed `HasHit=N` is retained
as an evaluated no-hit outcome. Legacy optional outputs not seen in any
selected run are marked `NOT_OBSERVED`; optional base evidence is reported as
required only with `--require-base-evidence`. This export does not include the
standalone Kraken2 NT branch.

### Base-level evidence for existing projects

New Step3/4 runs generate nucleotide evidence automatically. For completed
projects, derive missing evidence from existing contigs and gene-mapped BAMs:

```bash
mycospike backfill -w "$WD" -r all -t 8
mycospike collect \
    --wd "$WD" --gene "$WD/ref/CYP51A_wt.fasta" --require-base-evidence
```

Backfill preserves existing PAFs, BAMs and mapping summaries and adds missing
evidence with fingerprint sidecars. It reuses the existing gene-mapped BAMs;
FASTQ simulation, QC, assembly and read remapping are not repeated. Missing BAMs
produce an error. Legacy bundles collected without `--require-base-evidence`
report `base_evidence_complete=false` when evidence is incomplete.

See [base evidence and interpretation](docs/BASE_EVIDENCE.md) for recovery
categories, nucleotide tables and quality filters. Existing R coverage plots
remain unchanged; nucleotide tables are available for downstream annotation.

## Development and reproducibility

```bash
python -m unittest discover -s tests -p 'test_*.py' -v
bash tests/smoke_test_local_runner.sh
python -m pip wheel --no-deps . -w dist
python tests/check_installed_wheel.py dist/*.whl
```

Tests use small fixtures and mocked tools unless explicitly stated. Record the
code commit, reference checksums and environment with each analysis. Keep
sequencing data and private configuration outside the repository. Finish active
jobs before upgrading the code or changing their configuration.

## License

A project license has not yet been selected. This repository currently has no
`LICENSE` file.
