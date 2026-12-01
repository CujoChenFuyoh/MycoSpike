# Step5：两类 reads 对全基因组的覆盖审计

Step5 不做模拟、QC、组装或 CYP51A 重比对。默认依次运行两个独立分支：

| 查询 reads | 参考 | per-run 目录 / 文件前缀 | 汇总至 figure_data |
|---|---|---|---|
| synthetic target-only | Af293 genome | `target_readmap/afum_target_reads_to_genome` | `target_genome/mycospike_afum_target_reads_genome_coverage_summary.tsv` |
| mixed metagenomic QC | Af293 genome | `mixed_readmap/afum_mixed_reads_to_genome` | `mixed_genome/mycospike_afum_mixed_reads_genome_coverage_summary.tsv` |

每个分支保留 BAM/BAI、coverage、idxstats、flagstat、summary；`--make-bins` 增加
固定窗口 depth。不生成全基因组 PAF，因为覆盖审计直接使用 BAM；CYP51A PAF 仍由 Step4 生成。

## 当前绘图的五类 mapping

| 用途 | Mapping | 阶段 | 证据 |
|---|---|---|---|
| 基因/contig 恢复与碱基差异 | contigs → CYP51A | Step3 | cs/cg PAF、contig summary |
| 宏基因组基因检出与碱基支持 | mixed QC reads → CYP51A | Step4 | BAM、PAF、depth、raw/Q20 base counts |
| 全基因组审计 | mixed QC reads → Af293 | Step5 mixed | BAM、coverage、summary、可选 windows |
| 插入读段量审计 | synthetic reads → Af293 | Step5 target-only | BAM、coverage、summary、可选 windows |
| 插入来源基因对照 | synthetic reads → CYP51A | Step4 | BAM、PAF、depth、raw/Q20 base counts |

这五类覆盖当前目标图所需的 mapping。FungAMR catalogue 和坐标注释仍需单独保留；
位点覆盖与 ALT 支持统计是这些比对的派生证据，不是第六类 mapping。
背景物种组成读取设计表。只有继续追查背景 read 的物种来源或验证某个 contig 组装分支时，
才按需增加背景参考比对或 reads→contigs 等诊断，不纳入本次默认五类。

## 正常续跑

### 使用 MycoSpike 安装版

仅更新本机 ZIP 不会改变服务器上已经安装的 mycospike。先在分析环境中安装云端新版：

```bash
conda activate fungamr_meta
python -m pip install --upgrade --no-deps \
  "git+https://github.com/CujoChenFuyoh/MycoSpike.git@main"
hash -r
mycospike --version                          # 应为 mycospike 0.4.0 或更新版本
mycospike path                               # 当前安装包中的核心脚本目录
mycospike script mycospike_genome_coverage.py -- --help
```

已有 MycoSpike 项目不要重新 `mycospike init`。检查 `$WD/mycospike_config.sh`：`mycospike step5` 实际使用其中的
`PIPELINE_DIR`，不自动切换旧快照。若要运行安装版，将该变量改为上面 `mycospike path`
打印的**绝对目录**，并确认 `STEP5_READ_SET="both"`、`STEP45_FORCE=0`。
不要把安装包目录写为 WD；WD 仍是存放现有 input/temp/result 的原工作目录。

```bash
export WD=/path/to/SpikeIN
export MYCOSPIKE_CONFIG="$WD/mycospike_config.sh"
cd "$WD"
mycospike step5 --config "$MYCOSPIKE_CONFIG" -t 8 --jobs 1 --dry-run
mycospike step5 --config "$MYCOSPIKE_CONFIG" -t 8 --jobs 1
mycospike collect \
  --wd "$WD" --gene "$WD/ref/CYP51A_wt.fasta"
```

新 mixed-genome 汇总在 `figure_data/mixed_genome/`；旧 target-only 汇总仍在
`figure_data/target_genome/`。安装、运行和收集均不自动提交 PBS，也不改写已有配置。

### 使用源码目录

在 compute allocation 或本地分析环境内运行，无需重新生成 reads：

```bash
conda activate fungamr_meta
export WD=/path/to/SpikeIN
export CODE=/path/to/MycoSpike
export MYCOSPIKE_CONFIG="$WD/mycospike_config.sh"
cd "$WD"
mycospike step5 -t 8 --jobs 1
# 不指定范围：读取当前 plan 中实际存在的 run_index，允许编号有空缺。
mycospike collect --wd "$WD" --gene "$WD/ref/CYP51A_wt.fasta"
```

旧 target-only 结果会保持原文件名和表头。新 mixed mapping 只新增自己的结果。
如只需要补 mixed 分支，可在 `$WD/mycospike_config.sh` 设置 `STEP5_READ_SET="mixed"`。
低层单样品入口也支持：

```bash
THREADS=8 bash "$CODE/scripts/mycospike_step5_afum_target_reads_genome_cov.sh" \
  "$WD/input/mycospike/mycospike_permutation_plan.tsv" 1 -w "$WD" \
  --target-genome "$WD/ref/Afum_Af293.fasta" --read-set mixed --make-bins
```

## 完成判断

- 新结果：参考文件 SHA256、mix generation、输入路径/大小/mtime、fastp JSON、
  mapping 参数与工具版本一致，且 summary/coverage/idxstats/flagstat 的校验和通过，
  才输出 `[SKIP-MIXED]` / `[SKIP-TARGET-ONLY]`。线程数变化本身不触发重比对。
- 旧 target-only：检查原 generation、参考路径/长度/序列名称、目标读对数及必需表格，
  通过则 `[REUSE-LEGACY-TARGET]`。旧结果没有历史参考 SHA256，不能追溯证明其碱基内容；
  不会为它伪造新的强指纹，也不会静默覆盖它。
- 输入变化或输出损坏：报错，要求先检查，再显式 `--force`。可用 `--read-set`
  限定修复一个分支，不会因为一个分支缺失而自动重跑另一个有效分支。
- 两个同样品任务同时启动：锁阻止重复 mapping。被强制终止后的锁，必须先确认没有
  活跃作业，才手动移除。失败计算在临时目录进行，不覆盖已有成功结果。
- `--remove-bam` 会在成功后删除新 BAM/BAI；以后保留 summary 时不会自动重建 BAM。
  默认保留 BAM，便于审计。

## 指标口径

`ObservedMeanDepth` / `ObservedBreadthPct` 来自相应分支实际比对。
PE150 设计 coverage = target read pairs × 300 / genome bp，不再乘一次 2。
mixed 表的 `InputPairsFastq` 是所有 QC 读对数；`InputNominalBasesOverGenome`
也是所有 QC 输入的名义碱基量除以参考长度，**不是 Afum 实测 coverage**。
mixed 的实际 whole-genome depth 只能读取 `ObservedMeanDepth`。

mixed reads 对 Af293 的命中可能包含背景同源序列，不能仅凭这一步确认物种来源。
既有 CYP51A 来源审计、AFR 和 SNV 表不会被改动。

## 收集兼容性

旧项目尚无任何 mixed-genome 输出时，原 figure-data 收集仍可使用；COMPLETE.json
明确记录 mixed_genome_sample_count=0，不生成零值。如果存在部分 mixed 输出，
完整 collector 要求补齐当前 plan；缺失不当作 0。新 mixed 表与旧 target-only 表分开，
不修改现有 R 图的统计口径。
