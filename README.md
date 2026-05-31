# Snakemake ChIP-seq/DAP-seq 分析流程

## 概述

本流程是基于 Snakemake 构建的 ChIP-seq / DAP-seq 自动化分析 pipeline，适用于水稻 (*Oryza sativa*, ~374 Mb) 等物种。流程从原始 FASTQ 文件出发，完成数据质控、比对、去重、覆盖度计算、峰调用 (peak calling)、重复样本峰合并、差异结合分析、峰注释及 motif 分析。

### 实验设计

- **INPUT 组**: 基因组 DNA 对照 (control)，可包含 1 个或多个生物学重复
- **处理组 (IP/ChIP)**: 转录因子 pull-down 样本，可包含 1~N 个生物学重复

INPUT 组有多个样本时，自动使用 `samtools merge` 合并为统一的对照 BAM。处理组的每个重复样本独立与合并后的 INPUT 进行 callpeak，然后组内重复样本的峰按以下规则合并。

## 目录结构

```
chipseq_workflow/
├── config/
│   ├── config.yaml          # 主配置文件 (路径、参数)
│   ├── units.tsv            # 样本表 (group, sample, fastq1, fastq2)
│   └── contrast.tsv         # 差异分析对比表 (可选, 2+ 处理组时生效)
├── workflow/
│   ├── Snakefile            # 主入口 (解析配置, 定义 rule all)
│   ├── rules/
│   │   ├── common.smk       # 参考基因组准备 (解压, bowtie2 索引)
│   │   ├── qc.smk           # fastp 质控, FastQC/MultiQC, 样本相关性
│   │   ├── mapping.smk      # Bowtie2 比对, alignmentSieve 去重
│   │   ├── peak_calling.smk # bamCoverage, MACS3 callpeak, 峰合并, deeptools 热图
│   │   ├── quant.smk        # 峰计数矩阵 (SAF 格式转换)
│   │   ├── diffbind.smk     # DiffBind 差异结合分析 (条件性启用)
│   │   ├── annotation.smk   # ChIPseeker 峰注释
│   │   └── motif.smk        # HOMER motif 分析
│   ├── scripts/
│   │   ├── calc_genome_size.py           # 计算有效基因组大小
│   │   ├── merge_replicate_peaks.py      # 重复样本峰合并
│   │   ├── annotate_merged_peaks.py      # 合并峰的 narrowPeak/xls 标注
│   │   ├── make_diffbind_samplesheet.R   # DiffBind 样本表生成
│   │   ├── diffbind_v3.R                # DiffBind 差异分析
│   │   └── chipseeker_annotation.R      # ChIPseeker 峰注释
│   └── env/
│       ├── chipseq_base.yaml  # 基础工具 conda 环境 (可选)
│       └── chipseq_R.yaml     # R 包 conda 环境 (可选)
├── data/
│   ├── rawdata/             # 原始 FASTQ 文件 (或符号链接)
│   └── ref/                 # 参考基因组与注释文件
├── result/                  # 输出目录 (由 config.yaml 中的 workdir 指定)
└── run_snakemake_workflow.sh  # 启动脚本
```

## 配置说明

### config/config.yaml

| 参数 | 说明 |
|------|------|
| `workdir` | 输出目录，默认为 `result` |
| `units` | 样本表路径 (相对于 workdir) |
| `contrast` | 差异分析对比表路径 |
| `PE` | 是否双端测序 (`true` / `false`) |
| `ref.genome` | 参考基因组 FASTA 路径 |
| `ref.annotation` | 参考基因组 GTF/GFF 注释路径 |
| `ref.chrom_sizes` | 染色体大小文件 (.fai) |
| `genome_size` | 有效基因组大小 (排除 N 的 A+T+C+G 总和) |
| `bowtie2.threads` | Bowtie2 比对线程数 |
| `bowtie2.mapq_min` | 最小 MAPQ 过滤阈值 |
| `alignment_sieve.min_mapping_quality` | 去重阶段最小比对质量 |
| `alignment_sieve.sam_flag_exclude` | 去重阶段排除的 SAM flags |
| `macs3.qvalue` | MACS3 峰调用 q 值阈值 |
| `macs3.keep_dup` | MACS3 重复处理策略 (DAP-seq 建议 `all`) |
| `macs3.format` | MACS3 输入格式 (双端建议 `BAMPE`) |
| `peak_filter.min_score` | 峰过滤的 narrowPeak score 阈值 |
| `homer.e_value` | HOMER motif 富集 E 值阈值 |
| `skip_trimming` | 跳过 fastp 质控 (`true`/`false`) |

### config/units.tsv — 样本表

4 列，制表符分隔，**必须有表头**:

```
group	sample	fastq1	fastq2
INPUT	Input	DH5X_input_1.fq.gz	DH5X_input_2.fq.gz
IP	IP_Rep1	IP_1_1.fq.gz	IP_1_2.fq.gz
IP	IP_Rep2	IP_2_1.fq.gz	IP_2_2.fq.gz
```

- `group`: 实验分组。`INPUT` 组被自动识别为对照，其他组为处理组
- `sample`: 样本名称 (唯一)
- `fastq1` / `fastq2`: FASTQ 文件名，路径相对于 `data/rawdata/`

### config/contrast.tsv — 差异分析对比表 (可选)

2 列，制表符分隔，**无表头**。仅在存在 2 个及以上处理组时生效:

```
IP	INPUT
TreatmentA	TreatmentB
```

若不提供此文件且存在 2+ 处理组，流程会自动生成所有组的两两配对。

## Pipeline 流程

### 阶段 0: 参考基因组准备
| 步骤 | 规则 | 工具 |
|------|------|------|
| 解压参考文件 | `unzip_genome_annotation` | gzip / cp |
| 构建 Bowtie2 索引 | `build_bowtie2_index` | bowtie2-build |
| 生成 samples.tsv | `make_samples_file` | awk |

### 阶段 1: 数据质控
| 步骤 | 规则 | 工具 |
|------|------|------|
| 接头/质量修剪 | `trim_fastq` | fastp |
| 质量报告 | `fastqc_multiqc` | FastQC + MultiQC |

### 阶段 2: 比对与去重
| 步骤 | 规则 | 工具 |
|------|------|------|
| 比对 + MAPQ 过滤 + 排序 | `bowtie2_align` | bowtie2, samtools |
| 构建 BAM 索引 | `index_aligned_bam` | samtools index |
| 去重 + 二次过滤 | `alignment_sieve` | deeptools alignmentSieve |
| 排序 + 构建索引 | `sort_dedup_bam` | samtools sort/index |
| 合并 INPUT BAM | `merge_input_bams` (条件) | samtools merge |

### 阶段 3: 覆盖度与峰调用
| 步骤 | 规则 | 工具 |
|------|------|------|
| 覆盖度轨迹 (bin50) | `bam_coverage_bin50` | deeptools bamCoverage |
| 覆盖度轨迹 (bin10) | `bam_coverage_bin10` | deeptools bamCoverage |
| 峰调用 | `macs3_callpeak` | MACS3 (BAMPE) |
| 峰过滤 | `filter_peaks` | awk (score > 3) |

### 阶段 4: 组内重复样本峰合并

每个处理组的重复样本峰按以下规则合并：

| 重复数 | 合并规则 | 方法 |
|--------|----------|------|
| 1 | 直接使用该样本的峰 | pass-through |
| 2 | 必须在两个样本中都出现 (overlap > 50%) | `bedtools intersect -f 0.5 -r` |
| 3+ | 必须在至少 2 个样本中出现 | 所有两两配对取交集，合并 |

合并后生成 MACS3 兼容格式的 narrowPeak 和 xls 文件 (pileup/p-value/q-value 等统计量取均值)，峰命名格式为 `{group}_peak_{N}`。

### 阶段 5: 共识峰集与定量
| 步骤 | 规则 | 工具 |
|------|------|------|
| 跨组共识峰 | `merge_consensus_peaks` | bedtools merge |
| 峰计数矩阵 | `peak_count_matrix` | bedtools multicov |

### 阶段 6: 差异结合分析 (条件性)

仅当存在 ≥ 2 个处理组时启用:

| 步骤 | 规则 | 工具 |
|------|------|------|
| 生成样本表 | `make_diffbind_samplesheet` | R (DiffBind) |
| 差异分析 | `diffbind_analysis` | DiffBind + DESeq2 |

### 阶段 7: 注释与可视化
| 步骤 | 规则 | 工具 |
|------|------|------|
| 峰注释 | `chipseeker_annotation` | ChIPseeker |
| Motif 分析 | `homer_motif` | HOMER findMotifsGenome.pl |
| 信号热图 | `compute_matrix_peaks` + `plot_heatmap_peaks` | deeptools |
| 样本相关性 | `sample_correlation` + `plot_sample_correlation` | deeptools |

## 使用方法

### 1. 准备环境

```bash
# 激活 snakemake 环境
conda activate snakemake

# 分析工具环境 (需预先安装或通过 --use-conda 自动创建)
conda activate chipseq
```

### 2. 准备数据

```bash
cd chipseq_workflow

# 将原始 FASTQ 放入 data/rawdata/
cp /path/to/your/*.fq.gz data/rawdata/

# 将参考基因组和注释文件放入 data/ref/
cp /path/to/genome.fasta data/ref/
cp /path/to/annotation.gtf data/ref/
```

### 3. 修改配置

编辑 `config/config.yaml`，设置正确的参考文件路径和基因组大小。

编辑 `config/units.tsv`，填入你的样本信息。

### 4. 运行

```bash
# 预演 (查看将要执行的任务)
snakemake -n --use-conda

# 本地运行 (指定核心数)
snakemake --cores 8 --use-conda

# 后台运行
bash run_snakemake_workflow.sh

# 后台运行 (自定义核心数)
bash run_snakemake_workflow.sh --local 20
```

### 5. 断点续跑

Snakemake 自动检测已完成的任务，中断后再次运行相同命令即可从断点继续。

```bash
# 清理失败任务的元数据后重跑
snakemake --cleanup-metadata <规则名>
snakemake --cores 20 --use-conda
```

## 输出文件结构

```
result/
├── 01cleandata/              # fastp 质控后 FASTQ + HTML 报告
├── 02fastqc/                 # FastQC + MultiQC 报告
├── 03aligned/                # Bowtie2 比对结果 (排序后的 BAM)
├── 04dedup/                  # 去重后的 BAM (含索引)
├── 05coverage/               # bigWig 覆盖度轨迹 (bin50 + bin10)
├── 06peaks/
│   ├── macs3/                # MACS3 原始输出 (narrowPeak, xls, summits)
│   ├── filtered/             # 按 score 过滤后的峰
│   └── group/                # 组内重复合并峰 (BED + narrowPeak + xls)
├── 07consensus/
│   ├── all_merged_peaks.bed  # 跨组共识峰集
│   ├── merged_peaks.saf      # SAF 格式 (用于 featureCounts)
│   └── peak_count_matrix.txt # 峰计数矩阵 (含表头)
├── 08diffbind/               # DiffBind 差异分析结果 (2+ 处理组时)
├── 09motif/                  # HOMER motif 分析结果 (每个处理组)
├── 10annotation/             # ChIPseeker 峰注释 (txt + 饼图/柱状图/分布图)
├── 11qc/
│   ├── heatmap_pearsonCor.pdf  # 样本相关性热图
│   ├── pearsonCorr.rmOut.tab   # 相关性矩阵
│   ├── heatmap_signal.pdf      # 峰中心信号热图
│   └── matrix_peaks.gz         # deeptools computeMatrix 输出
└── logs/                     # 各步骤日志文件
```

## 重复样本峰合并规则详解

### 2 个重复

```bash
bedtools intersect -f 0.5 -r -wa -a rep1_peaks.bed -b rep2_peaks.bed \
  | sort -k1,1 -k2,2n | bedtools merge -i -
```

`-f 0.5` 指定至少 50% 重叠，`-r` 要求 reciprocal (双向满足)。结果仅保留两个样本中**都出现**的峰。

### 3+ 个重复

对所有的 C(N,2) 两两组合执行 `bedtools intersect -f 0.5 -r`，然后将所有配对结果合并。任一峰在 ≥ 2 个样本中出现，必然被至少一个配对捕获。

## 依赖

### 必需工具 (chipseq conda 环境)

| 工具 | 用途 |
|------|------|
| bowtie2 | 序列比对 |
| samtools | BAM 处理 |
| bedtools | 峰操作 |
| deeptools | 覆盖度计算、热图 |
| MACS3 | 峰调用 |
| HOMER | Motif 分析 |
| fastp | 接头/质量修剪 |
| FastQC / MultiQC | 质量报告 |
| Python 3.8+ (pandas) | 配置解析、辅助脚本 |

### R 包 (chipseq conda 环境)

| 包 | 用途 |
|------|------|
| DiffBind | 差异结合分析 |
| ChIPseeker | 峰注释 |
| GenomicFeatures / txdbmaker | 注释数据库构建 |
| DESeq2 | 差异分析统计 |
| tidyverse / dplyr / ggplot2 | 数据处理与可视化 |

### Snakemake

需要 Snakemake ≥ 7.0，可单独安装于独立环境。

## 注意事项

1. **DAP-seq 的特殊性**: DAP-seq 使用基因组 DNA 作为对照，`macs3.keep_dup` 应设为 `all` (保留所有重复 reads)
2. **基因组大小**: 水稻 IRGSP-1.0 有效基因组大小约 374,305,986 bp，其他物种请通过 `genomeSize.py` 计算后填入 `config.yaml`
3. **差异分析**: 仅有 1 个处理组时自动跳过 DiffBind，但 motif 分析和峰注释始终运行
4. **INPUT 合并**: 多个 INPUT 样本自动使用 `samtools merge` 合并后作为统一对照
5. **断点续跑**: 流程中的 `.bam` 文件设为 `protected()`，防止被 Snakemake 自动清理
