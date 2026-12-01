# MycoSpike 真菌 spike-in 分析流程

[English](README.md) | [简体中文](README.zh-CN.md)

当前版本 `0.4.0`。更新记录见 [CHANGELOG.md](CHANGELOG.md)。

MycoSpike 用于评估不同宏基因组背景、目标 reads 比例、测序深度和随机种子下的目标基因
检出与恢复效果。流程生成带审计记录的双端 reads、组装 contigs、计算基因及基因组
覆盖度，并收集总体统计图和 alignment-block 图需要的输入。

## 从这里开始

| 任务 | 文档 |
| --- | --- |
| 首次运行与最少命令 | [快速上手](docs/QUICKSTART.zh-CN.md) |
| 环境、manifest、基因组下载与 plan | [安装与输入准备](docs/INSTALL.zh-CN.md) |
| 各阶段输入、输出与指标定义 | [流程参考](docs/WORKFLOW.md) |
| 从输入准备到绘图的逐段测试 | [逐步 runbook](runbook.sh) |
| 绘图输入、原生 R 和 WSL 调用 Windows R | [绘图说明](RUNBOOK_FIGURES_README.txt) |
| 普通 PBS 与 PBS array | [调度脚本示例](pbs_example/README.md) |
| Step5 输出、安装版核心与续跑 | [全基因组覆盖审计](docs/STEP5_GENOME_COVERAGE.zh-CN.md) |
| 失败任务、旧结果与来源信息 | [故障排查](docs/TROUBLESHOOTING.zh-CN.md) |
| 仓库整理与待改进事项 | [核对清单](docs/REVIEW_CHECKLIST.zh-CN.md) |

## 统一分析入口

### 下载与安装

在 Linux、Ubuntu 或 WSL 的 Bash 中执行，使用已准备好的分析环境。
`pip` 安装 MycoSpike 代码；生信分析软件由当前环境提供。

```bash
conda activate fungamr_meta
git clone https://github.com/CujoChenFuyoh/MycoSpike.git
cd MycoSpike
python -m pip install .
mycospike --version
```

如果已经 clone，直接进入原仓库目录，不必再次下载。安装后应显示 `mycospike 0.4.0`
或更新版本。

### 配置新项目

代码与分析数据分开存放。在刚下载的代码目录中执行：

```bash
export CODE="$PWD"
export WD="$HOME/SpikeIN"
mycospike init --workdir "$WD" --pipeline-dir "$CODE"
export MYCOSPIKE_CONFIG="$WD/mycospike_config.sh"
mycospike doctor
```

`init` 创建一份配置并保留已有文件。请核对 `$WD/mycospike_config.sh` 中的路径。
`doctor` 检查软件，并提示尚未准备的输入。随后按输入教程或 runbook 准备 manifest、
下载参考基因组，再生成 permutation plan 和 background plan。

已有项目继续使用原 config，将 `MYCOSPIKE_CONFIG` 指向它，跳过 `init`。
`mycospike stepN` 实际使用 config 中的 `PIPELINE_DIR`；更新安装包不会替换之前导出的
代码快照。若要运行安装版，将该变量设为 `mycospike path` 输出的绝对目录；若运行当前
源码，则保留仓库目录。

### 运行分析

准备好 plan 和参考序列后，先测试两个原始任务 ID：

```bash
mycospike step1 -t 4 -m 4 --jobs 1
mycospike step2 1-2 -t 1 -m 4 --jobs 1
mycospike step3 1-2 -t 4 -m 16 --jobs 1
mycospike step4 1-2 -t 4 --jobs 1
mycospike step5 1-2 -t 4 --jobs 1
```

Step3 包括 fastp QC、metaSPAdes 和 contig→gene mapping。Step4 分别将 mixed
metagenome QC reads 和保留的 synthetic target-only reads 比对到目标基因，
生成独立的 BAM、PAF、depth 及 raw/Q20 碱基计数。Step5 再将这两类 reads 分别比对
到目标全基因组，各自保存输出并独立判断续跑。

任务选择使用 plan 原始 `run_index`，不是随机种子，也不是含表头的文本行号。
省略 ID 范围时，选择 plan 中实际存在的所有 ID。使用 `--dry-run` 预览任务选择。
完整且兼容的结果会复用；确认要重建某阶段时才添加 `--force`。

`mycospike stepN` 在当前分配的资源内执行。`--jobs` 控制并行样品数，`-t` 传递给每个
样品内的分析工具，`-m` 设置支持该选项的软件内存。这些参数不向调度系统申请资源，
也不是全流程 CPU 上限。Step4/5 的比对和排序可能同时执行，CPU 配额需要在
`-t × --jobs` 之外为排序和 I/O 预留空间。

在 HPC 上，将这些命令放入服务器自己的 PBS 或 Slurm 脚本，在计算节点运行大任务。
`bash scripts/mycospike_submit.sh ...` 是源码兼容入口，使用同一套本地执行逻辑，不会调用 `qsub`。
调度模板保存在 `pbs_example/`。

## 选择需要的结果

- **组装恢复评估：**运行 Step1-3，再收集 contig mapping 结果。
- **Reads 与 contigs 比较：**增加 Step4，保留 PAF/depth。
- **Alignment/site 图：**Step3/4 提供三类 gene alignment；统一绘图输入还包括
  Step5 全基因组 summary/windows。
- **全基因组审计：**Step5 分别将 synthetic 和 mixed-QC 的覆盖结果保存到
  `target_readmap/` 和 `mixed_readmap/`。
- **可选分析：**Kraken2 分类、VAMB binning（`step3b`）。Step5 coverage windows
  是基因组区间，与 VAMB bins 不同。

若要生成完整绘图输入，synthetic target-only reads 需保留到 Step4，
并完成所需的 Step5 输出。随后收集：

```bash
mycospike collect \
    --wd "$WD" --gene "$WD/ref/CYP51A_wt.fasta"
```

下载完整 `figure_data/`，使用仓库 R 脚本在本地绘图。收集会复用已有 mapping，
不会运行 R。确认完整输入包有效并备份后，仅绘图不再需要原始 FASTQ、BAM 或
contig FASTA。

## 数据结构与指标解释

项目包含 `mycospike_config.sh`、`input/mycospike/`、`ref/`、背景 reads、
`temp/mycospike_permutation/` 下的逐样品目录、`result/`、`figure_data/`、
`figure_output/` 和 `logs/`。背景数据的位置可以在 config 中指定。

当前支持 `read_fraction` 丰度模式。读对计数、fastp 输入量和 mix generation
检查用于保持各阶段一致。PE150 设计 coverage 为目标 read pairs × 300 bp /
目标基因组长度；实测 coverage 来自对应 reads 群体的实际比对。

基因恢复与参考位点覆盖衡量序列恢复和位点可评估性。Step3 的空 VCF 与 `VarN=0`
是未实施 variant analysis 的旧占位输出。碱基证据用于下游等位基因核查；catalogue
注释和经过验证的变异判定标准仍需单独应用。

单项汇总脚本可以收集已有样品，但某一分支完全没有输出时仍可能退出。统一的
`figure_data` 收集默认严格核对选定 plan。作业尚未跑齐时，可单独收集已有结果：

```bash
mycospike collect \
    --wd "$WD" --gene "$WD/ref/CYP51A_wt.fasta" --allow-partial
```

部分收集写到 `$WD/figure_data_partial/`，不覆盖 `result/`、完整的
`figure_data/` 或任何上游结果。`collection_status.tsv` 列出逐 run 核对状态，
`missing_results.tsv` 和 `collection.log` 列出缺失、空文件和验证失败的路径；
`summaries/` 只汇总可用的行，`runs/` 保留对应文件。`PARTIAL.json` 记录收集数量；
没有 `COMPLETE.json`，因此不能充当完整队列的直接绘图输入。缺失不填 0，真实
`HasHit=N` 单独保留。没有观察到的可选分支标作 `NOT_OBSERVED`。此命令不收集
独立的 Kraken2 NT 结果。
缺失结果应保持缺失，不作为生物学零值。指标定义及绘图分母见流程与绘图说明。

### 已有项目的碱基证据

新 Step3/4 自动生成碱基证据。对已完成的项目，可从原 contigs 和 gene-mapped
BAM 补充缺失证据：

```bash
mycospike backfill -w "$WD" -r all -t 8
mycospike collect \
    --wd "$WD" --gene "$WD/ref/CYP51A_wt.fasta" --require-base-evidence
```

Backfill 保留已有 PAF、BAM 和 mapping summary，并为补充证据添加指纹文件。
它复用已有 gene-mapped BAM，不重复模拟 FASTQ、QC、组装或 reads mapping。
缺失 BAM 时会报错。旧数据若不加 `--require-base-evidence` 收集，证据不完整时
会记录 `base_evidence_complete=false`。

恢复分类、碱基表及质量过滤见[碱基证据说明](docs/BASE_EVIDENCE.md)。既有 R 覆盖图
保持兼容，碱基表可用于后续位点注释。

## 开发与可复现性

```bash
python -m unittest discover -s tests -p 'test_*.py' -v
bash tests/smoke_test_local_runner.sh
python -m pip wheel --no-deps . -w dist
python tests/check_installed_wheel.py dist/*.whl
```

除非明确说明，测试使用小型输入和模拟工具。每次分析保存代码 commit、参考序列
校验和及环境记录。测序数据和私人 config 保存在仓库外；等待活跃任务结束后再升级
代码或修改其配置。

## 许可证

项目许可证尚未选定，仓库目前不含 `LICENSE` 文件。
