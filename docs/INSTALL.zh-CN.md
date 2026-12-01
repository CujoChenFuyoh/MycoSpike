# 安装、从零准备输入与跨服务器运行

本页详细说明环境、manifest、genome下载、plan和跨服务器运行。
最少命令见[快速上手](QUICKSTART.zh-CN.md)，阶段定义见[WORKFLOW](WORKFLOW.md)。

本地逐段测试及出图见 [runbook.sh](../runbook.sh) 第 0–15 段；所有脚本统一通过 `CODE` 调用。
`.gitattributes` 将文本文件固定为 LF，不需要更改 Windows Git 的全局 `core.autocrlf`。

**运行入口：`mycospike stepN` 在当前环境直接运行任务。**
激活环境后运行 `mycospike step2 1-100`，默认顺序处理原 plan 中的 run_index 1–100。
不要在 HPC 登录节点直接执行重分析；把同一句命令放进自己的 PBS 作业。
调度外壳和分析命令分开；普通PBS和array采用同一分析入口。

## 1. 安装和配置

```bash
conda activate fungamr_meta
git clone https://github.com/CujoChenFuyoh/MycoSpike.git
cd MycoSpike
python -m pip install .
mycospike --version
export CODE="$PWD"
export WD="$HOME/SpikeIN_local_test"
mycospike init --workdir "$WD" --pipeline-dir "$CODE"
export MYCOSPIKE_CONFIG="$WD/mycospike_config.sh"
nano "$MYCOSPIKE_CONFIG"
mkdir -p "$WD/input/mycospike" "$WD/ref" "$WD/temp" "$WD/result"
mycospike doctor --config "$MYCOSPIKE_CONFIG"
```

已有克隆目录时不要覆盖重克隆。已有配置时不要再次 init，直接指定 `MYCOSPIKE_CONFIG`。
pip 只安装流程代码，不安装分析工具，也不复制实验输入。也可从 Git URL 安装：

```bash
python -m pip install 'git+https://github.com/CujoChenFuyoh/MycoSpike.git@main'
mycospike init --workdir /path/to/SpikeIN
```

不指定 `--pipeline-dir` 时，核心代码冻结到当前安装版本对应的 `.mycospike/core-<version>/`，防止以后的 pip 升级悄悄替换当前实验代码。
Git URL 只能安装已经推送的代码；本地改动使用 `pip install .`。
可用 `mycospike export /path/to/new_core` 导出带校验清单的核心代码和 examples；不会覆盖已有目录。
离线安装可先 `python -m pip wheel --no-deps . -w dist`，复制 wheel 后用 `pip install --no-index --no-deps 文件.whl`。
正式分析固定已推送的 commit SHA 和测试过的 Conda explicit lock。

## 2. 一个环境，路径由使用环境决定

`fungamr_meta` 内已有 datasets、Java 和分析软件时，不另建下载环境。下载器直接调用 PATH 中的 `datasets`，
Step3 也直接调用当前环境中的 fastp、SPAdes 和 minimap2，不再反复 `conda run`。
配置里的 Java/BBMap 路径默认留空；发行版不固定任何电脑的路径。

已有环境的名字不代表 BBMap 一定装在环境内。`environment.yml` 列出了 `bbmap`，
但 `pip install` 不安装这些外部软件。先运行 `conda list -n fungamr_meta bbmap`，
再核对下面两个 launcher 的真实位置。完整的同环境安装、官方归档下载、版本固定、
配置与 PBS 检查代码见 [BBMap 下载与安装说明](BBMAP.zh-CN.md)。独立安装也可继续
使用该环境的 Java，不需要另建 BBMap 环境。

```bash
command -v datasets
datasets version
command -v java
readlink -f "$(command -v java)"
java -version
command -v randomreadsmg.sh
command -v randomreads.sh
```

如果 BBMap 是另行安装、没有进入 PATH，可在私有配置中填写：

```bash
BBMAP_DIR="/absolute/path/bbmap"
# 或分别设置：
RANDOMREADSMG_SH="/absolute/path/bbmap/randomreadsmg.sh"
RANDOMREADS_SH="/absolute/path/bbmap/randomreads.sh"
```

上述显式路径优先于 Conda/PATH。切换为环境内 BBMap 时，先清空原配置中这三项，
在新终端激活环境并重新核对路径；不要仅安装一份新软件而继续调用旧目录。

Step1 用 RandomReadsMG 生成群落背景，Step2 用 RandomReads 为多 contig 目标生成精确的总 reads 对数。
BBMap 目录需包含配套的 Java class 和辅助脚本；不能只复制单个 launcher。
部分 PBS 系统需要在作业脚本中显式指定 Java。这个例外写在
[普通 PBS](../pbs_example/pbs.pbs) 和 [PBS array](../pbs_example/pbs_array.pbs) 的注释示例里，
放在 `conda activate` **之后**，按真实环境解析 `bin/java` 的符号链接；通常无需启用。

默认配置为小规模试跑：一般每任务 4 线程，Step2 为固定 seed 可重复性默认 1 线程，模拟 Java heap 4g、SPAdes 16 GB。
真实宏基因组可能需要更多资源，按作业申请调整。`--jobs 4` 会叠加四份资源，不是共用四线程。
doctor 只做工具/基础路径检查，不证明样品数据完整；尚未生成的 plan/reference 会提示 warning。

## 3. Prepare manifest → 下载 genome

下面只用于**新的独立试跑目录**。已有实验不要重新生成 manifest/plan 或更改 ID/随机种子。
示例背景表是两个物种的演示数据，不代表原始研究群落。实际分析改成你的物种丰度表。
输入列为 `Name`、`NCBI ID`、`NCBI Rank`、`Summed base count`；
可用 prepare 脚本的 `--help` 查看自定义列名参数。

```bash
source "$MYCOSPIKE_CONFIG"
mycospike prepare-manifest \
  --input "$PIPELINE_DIR/examples/taxa_demo.tsv" \
  --outdir "$WD/input/mycospike" --topN 2 \
  --target-name 'Aspergillus fumigatus' --target-taxid 330879 \
  --target-genome-id Afum --target-fasta "$WD/ref/Afum_Af293.fasta"

mycospike download-genomes \
  --manifest "$WD/input/mycospike/community_manifest.tsv" \
  --out-manifest "$WD/input/mycospike/community_manifest.downloaded.tsv"

cat "$WD/input/mycospike/download_failed.tsv"
test -s "$WD/ref/Afum_Af293.fasta"
```

manifest 的六列是 `genome_ID name taxid rel_abund fasta role`，实际以 Tab 分隔。
目标行先为 `role=target, rel_abund=0`，spike 比例在生成 plan 时指定。
新示例用 [Af293 菌株 taxid 330879](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=330879)；
不能仅凭物种层级 taxid 就保证下载的是指定菌株。已有实验仍保留原 ID，单独核对参考序列身份。
下载器复用已有非空 FASTA；优先 reference，否则按组装级别回退。回退包可能包含很多 genome，
不是保证每次仅下载一个。`--threads` 目前不实现并行下载。
失败诊断在 `download_logs/`；背景下载失败会剔除并重新归一化，必须先审核失败列表。
目标下载失败会报错。正式分析保留 `--keep-tmp` 的 assembly report、FASTA 和 SHA-256。
目标基因 `ref/CYP51A_wt.fasta` 必须另行提供并验证，本下载器不自动提取 CYP51A。

## 4. 测试 genome 与生成小规模 plan

```bash
source "$PIPELINE_DIR/scripts/mycospike_environment.sh"
mycospike test-genomes \
  --manifest "$WD/input/mycospike/community_manifest.downloaded.tsv" \
  --out-manifest "$WD/input/mycospike/community_manifest.tested.tsv" \
  -w "$WD" --test-pairs 200 --readlen 150 --seed 999

mycospike --makeplan \
  --manifest "$WD/input/mycospike/community_manifest.tested.tsv" \
  --out "$WD/input/mycospike/mycospike_permutation_plan.tsv" \
  --sample-prefix Pilot_Afum \
  --target-name 'Aspergillus fumigatus' --target-taxid 330879 \
  --target-genome-id Afum --target-fasta "$WD/ref/Afum_Af293.fasta" \
  --target-abundances '0.01' --total-pairs '1000000' --seeds '1-2' --readlen 150

mycospike make-background-plan \
  --plan "$WD/input/mycospike/mycospike_permutation_plan.tsv" \
  -w "$WD" --outdir "$WD/temp/mycospike_background" --background-seed 1000
```

结果是 1 个背景条件、2 个 permutation。兼容性测试会剔除失败背景并归一化；
先核对 `randomreadsmg_genome_test/` 下的 summary/log，再决定是否接受群落变化。
低深度用于检查能否执行，不要求一定检出目标基因。扩大规模前核对 FASTQ 审计、工具版本和参考基因组。

Step1 会记录背景 FASTQ 的实际来源对数；Step2 对背景作精确、均匀的下采样，用 RandomReads
生成全目标基因组范围的精确总对数，再按固定 seed 成对交错写成每个 mate 只有一个 gzip member。
`design/read_mix_audit.tsv` 记录设计数、实际数、输出大小和本次 mix generation ID。Step3 要求 fastp JSON 中
`before_filtering.total_reads == 2 * total_pairs`；Step5 还会独立要求
`TargetPairsFastq == TargetPairsDesign`。任一不一致都会停止，不会被当作未检出。

## 5. 相同入口用于直接运行、普通 PBS 和 array

```bash
conda activate fungamr_meta
cd "$PIPELINE_DIR"
mycospike step1 1 -t 4 -m 4
mycospike step2 1-2 -t 1 -m 4
mycospike step3 1-2 -t 4 -m 16
mycospike step4 1-2 -t 4
mycospike step5 1-2 -t 4
# 或在 Step3 后用 step45 1-2 一起做 Step4/5。
# 可选：mycospike step3b 1-2 -t 4
```

step1 的数字是 background plan 的 `bg_index`，其他步骤是原 permutation plan 的 `run_index`。
不是 Seed、目标物种 ID，也不是包含表头的文件行号。单数字只跑一个 ID，省略则跑表中全部 ID。
支持保留原编号的子集表；不自动重新编号。任何缺失/重复 ID 在开始计算前报错。
`--dry-run` 只验证选择范围和入口，不会检查所有 FASTQ 是否完整。
`mycospike run stepN` 仍作为兼容写法。
`-t/--threads` 可在每次运行时覆盖该步骤的线程数。Step1/2 的
`-m/--memory GB` 设置 BBMap Java heap，Step3 则设置 metaSPAdes 内存。
内存值只要求为正整数，不设人为上限。Step3b/4/5/45 没有可靠的程序总内存
参数，因此会拒绝 `--memory`，避免产生已经限制内存的错觉。PBS/Slurm 的实际
内存仍由用户在调度脚本中申请，不能由 `mycospike stepN` 代替。

Step3 默认在 fastp QC 后使用 metaSPAdes `--only-assembler`，跳过 BayesHammer
reads 纠错。在实际使用的 `mycospike_config.sh` 中通过以下参数控制：

```bash
STEP3_ONLY_ASSEMBLER=1  # 默认：跳过 BayesHammer，不跳过 fastp
# STEP3_ONLY_ASSEMBLER=0  # 恢复原生 reads 纠错后再拼接
```

老 config 没有该项时也默认 `1`。这与 `STEP3_SKIP_QC` 不同，后者才是跳过 fastp。
模式写入 `asm/MYCOSPIKE_ASSEMBLY_MODE` 和 `STEP3_SUCCESS`；模式改变，或旧 assembly 没有
模式记录时，需显式用 Step3 `--force` 重建，不能把旧 contigs 自动改标为新模式。
直接调用 Step3 脚本时使用 `--only-assembler`（默认）或 `--with-error-correction`。
切换模式后重新收集结果和绘图输入；纠错与不纠错是不同处理条件，不默认检出性能等同。

普通 PBS 示例的计算部分是：

```bash
conda activate fungamr_meta
mycospike step2 1-100 -t 1 -m 4 --jobs 1
```

支持 array 时，每个子任务只运行自己的 ID：

```bash
ROW="${PBS_ARRAY_INDEX:-${PBS_ARRAYID:-}}"
mycospike step2 "$ROW" -t 1 -m 4 --jobs 1
```

**不能写成 `1-$ROW`**，否则每个 array 子任务都会重复处理前面样品。
完整头部、读取唯一config启动环境、可选Java设置和提交命令见
[pbs_example/README.md](../pbs_example/README.md)。
PBS 的 queue/account/resource 语法由用户按服务器调整，核心流程没有固定 PBS 要求。
根目录旧 `_array.pbs` 已移除；普通PBS和array都使用 `pbs_example/` 中的通用模板。

## 6. 继续旧实验、汇总和备份

```bash
conda activate fungamr_meta
export MYCOSPIKE_CONFIG=/path/to/existing/mycospike_config.sh
mycospike step2 11-20 -t 1 -m 4 --dry-run
mycospike step2 11-20 -t 1 -m 4 --jobs 1
# 相应完成后，按同样范围运行 step3，再 step45。
```

原输入、背景 FASTQ/index、plan 中的绝对路径仍需有效，clone/pip 不会迁移这些数据。
旧配置的 `/EDIT_ME/` 或失效 Java 路径需清空或修正；在调用前主动激活环境。
保留 `STEP2_KEEP_TARGET_READS=1` 供 Step5 使用。不要同时操作同一个样品，或重建仍被消费的背景。
当前流程通过计数审计和mix generation核对reads来源。旧结果迁移、参考变化和重建顺序
见[故障与续跑](TROUBLESHOOTING.zh-CN.md)，不要把新reads与旧QC/assembly混用。
`--force` 可能删除指定样品已有 assembly/binning，只对已核对的 row 使用。
每次执行都有 `logs/local/.../summary.tsv` 和 `row_N.log`，部分失败时继续尝试其余选定样品，最终返回非零。
Step3 是 fastp QC，不是 FastQC；Step5 的 coverage bins 不是 VAMB genome bins。
Step3 的空 VCF/`VarN=0` 仍是占位，不能当作完成 fungAMR 突变检测。

收集命令见[快速上手](QUICKSTART.zh-CN.md#4-收集和绘图)，绘图输入见
[绘图说明](../RUNBOOK_FIGURES_README.txt)。PAF默认保留，供read/contig alignment-block图使用。
无需全部重复结束才能收集，但必须对照 plan 核对缺失 ID，不能把缺失当零。
只做 reads/contigs 时不用等 VAMB；按图需要额外备份 per-base depth 和 genome coverage window 表。
不要在任务运行期间升级代码或更改配置。
