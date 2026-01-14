# nonDEG_DET Pipeline

**非差异基因的差异转录本（DTx_nonDEG）分析流程**

本流程用于识别在基因层面无显著差异、但在转录本层面存在显著差异的转录本，揭示可变剪接调控。

---

## 📦 Docker 镜像

**Docker Hub 镜像：** `kim0418/nondeg-det-pipeline:latest`

### 包含软件

| 类别 | 软件 | 版本 | 用途 |
|------|------|------|------|
| 质控 | fastp | 0.23.4 | 原始测序数据过滤 |
| 比对 | HISAT2 | 2.2.1 | RNA-seq 比对到参考基因组 |
| 计数 | featureCounts (Subread) | 2.0.6 | 基因/转录本表达定量 |
| 辅助 | samtools | 1.19 | BAM 文件处理 |
| 统计 | R | 4.5.x | 差异分析 |
| R包 | edgeR, limma, BiocParallel, data.table, optparse | - | DTU 分析 |
| 脚本 | Python 3 | 3.10+ | 数据整合 |
| Python包 | pandas, tqdm, numpy | - | 数据处理 |

---

## 🚀 快速开始

### 方式 1：使用 Docker 命令（推荐用于单次运行）

#### 1. 拉取镜像

```bash
docker pull kim0418/nondeg-det-pipeline:latest
```

#### 2. 运行容器

**交互式进入容器：**

```bash
docker run -it --rm \
    -v /your/data:/data \
    kim0418/nondeg-det-pipeline:latest
```

**直接运行脚本：**

```bash
# 查看脚本帮助
docker run --rm kim0418/nondeg-det-pipeline:latest \
    bash /pipeline/featurecounts_baseongene.sh --help

# 运行基因计数
docker run --rm \
    -v /your/data:/data \
    kim0418/nondeg-det-pipeline:latest \
    bash /pipeline/featurecounts_baseongene.sh \
    -b /data/align_all \
    -c /data/samples.csv \
    -g /data/Genome \
    -o /data/FeatureCounts_gene
```

---

### 方式 2：使用 Docker Compose（推荐用于批量分析）

#### 1. 创建 `docker-compose.yml`

在你的工作目录创建 `docker-compose.yml` 文件：

```yaml
version: "3.9"

services:
  nondeg-det:
    image: kim0418/nondeg-det-pipeline:latest
    container_name: nondeg-det-pipeline
    volumes:
      # 挂载你的数据目录
      - /your/data:/data
      # 可选：挂载输出目录
      - /your/output:/output
    working_dir: /pipeline
    # 保持容器运行（用于交互）
    stdin_open: true
    tty: true
    command: /bin/bash
```

#### 2. 启动容器

```bash
# 启动容器（后台运行）
docker compose up -d

# 进入容器执行命令
docker compose exec nondeg-det bash

# 查看日志
docker compose logs -f

# 停止容器
docker compose down
```

#### 3. 在容器内运行分析

```bash
# 进入容器
docker compose exec nondeg-det bash

# 然后在容器内执行分析命令（见下面的流程步骤）
```

---

### 方式 3：Docker Compose 直接运行完整流程

创建一个更高级的 `docker-compose.yml`，自动执行分析：

```yaml
version: "3.9"

services:
  # 基因层面计数
  gene-counts:
    image: kim0418/nondeg-det-pipeline:latest
    container_name: nondeg-gene-counts
    volumes:
      - /your/data:/data
    command: >
      bash /pipeline/featurecounts_baseongene.sh
      -b /data/align_all
      -c /data/samples.csv
      -g /data/Genome
      -o /data/FeatureCounts_gene
      -t 12
      -p 4

  # 转录本层面计数
  transcript-counts:
    image: kim0418/nondeg-det-pipeline:latest
    container_name: nondeg-transcript-counts
    volumes:
      - /your/data:/data
    command: >
      bash /pipeline/featurecounts_baseontran.sh
      -b /data/align_all
      -c /data/samples.csv
      -g /data/Genome
      -o /data/FeatureCounts_tx
      -t 12
      -p 4

  # 合并基因计数
  combine-gene:
    image: kim0418/nondeg-det-pipeline:latest
    container_name: nondeg-combine-gene
    volumes:
      - /your/data:/data
    depends_on:
      - gene-counts
    command: >
      python3 /pipeline/generate_combined_tables_gene.py
      -m /data/samples.csv
      -i /data/FeatureCounts_gene
      -o /data/combined_counts/gene

  # 合并转录本计数
  combine-transcript:
    image: kim0418/nondeg-det-pipeline:latest
    container_name: nondeg-combine-transcript
    volumes:
      - /your/data:/data
    depends_on:
      - transcript-counts
    command: >
      python3 /pipeline/generate_combined_tables_tran.py
      -m /data/samples.csv
      -i /data/FeatureCounts_tx
      -o /data/combined_counts/tx

  # DTU 分析
  dtu-analysis:
    image: kim0418/nondeg-det-pipeline:latest
    container_name: nondeg-dtu-analysis
    volumes:
      - /your/data:/data
    depends_on:
      - combine-gene
      - combine-transcript
    command: >
      Rscript /pipeline/analyse_DET_fifo_high_threshold_addpair_groupmean_cpm.R
      -s Bombyx_mori
      --gtf-dir /data/Genome
      --gene-dir /data/combined_counts/gene
      --tx-dir /data/combined_counts/tx
      -m /data/samples.csv
      -o /data/DTU_results
      --fdr 0.05
      --logfc 1
      -w 4
```

运行完整流程：

```bash
# 按顺序执行所有步骤
docker compose up

# 或者后台运行
docker compose up -d
```

---

## 📋 流程步骤

### Step 0: 数据预处理（可选，如已有 BAM 可跳过）

```bash
docker run --rm \
    -v /your/data:/data \
    kim0418/nondeg-det-pipeline:latest \
    bash -c "
    fastp -i /data/raw_R1.fq.gz -I /data/raw_R2.fq.gz \
          -o /data/clean_R1.fq.gz -O /data/clean_R2.fq.gz \
          -h /data/fastp_report.html
    
    hisat2 -p 8 -x /data/hisat2_index/genome \
           -1 /data/clean_R1.fq.gz -2 /data/clean_R2.fq.gz \
           | samtools sort -@ 4 -o /data/sample.sorted.bam
    
    samtools index /data/sample.sorted.bam
    "
```

---

### Step 1a: 基因层面计数

```bash
docker run --rm \
    -v /your/data:/data \
    kim0418/nondeg-det-pipeline:latest \
    bash /pipeline/featurecounts_baseongene.sh \
    -b /data/align_all \
    -c /data/samples.csv \
    -g /data/Genome \
    -o /data/FeatureCounts_gene \
    -t 12 \
    -p 4
```

### Step 1b: 转录本层面计数

```bash
docker run --rm \
    -v /your/data:/data \
    kim0418/nondeg-det-pipeline:latest \
    bash /pipeline/featurecounts_baseontran.sh \
    -b /data/align_all \
    -c /data/samples.csv \
    -g /data/Genome \
    -o /data/FeatureCounts_tx \
    -t 12 \
    -p 4
```

**参数说明（两个脚本参数相同）：**

| 参数 | 说明 |
|------|------|
| `-b, --bam-dir` | BAM 文件目录 (含 *.sorted.bam) |
| `-c, --csv` | 样本信息 CSV (含 ScientificName, Run, LibraryLayout) |
| `-g, --genome-dir` | GTF 目录 (含 <species>.gtf) |
| `-o, --output-dir` | 输出目录 |
| `-t, --threads` | 每个任务线程数 (默认: 12) |
| `-p, --parallel` | 并行任务数 (默认: 4) |

**两个脚本的区别：**
- `featurecounts_baseontran.sh`：使用 `-g transcript_id` 进行转录本层面计数
- `featurecounts_baseongene.sh`：使用 `-g gene_id` 进行基因层面计数

---

### Step 2: 合并计数矩阵

**基因层面：**

```bash
docker run --rm \
    -v /your/data:/data \
    kim0418/nondeg-det-pipeline:latest \
    python3 /pipeline/generate_combined_tables_gene.py \
    -m /data/samples.csv \
    -i /data/FeatureCounts_gene \
    -o /data/combined_counts/gene
```

**转录本层面：**

```bash
docker run --rm \
    -v /your/data:/data \
    kim0418/nondeg-det-pipeline:latest \
    python3 /pipeline/generate_combined_tables_tran.py \
    -m /data/samples.csv \
    -i /data/FeatureCounts_tx \
    -o /data/combined_counts/tx
```

**参数说明：**

| 参数 | 说明 |
|------|------|
| `-m, --meta` | 样本信息 CSV (含 ScientificName, Run) |
| `-i, --input-dir` | featureCounts 输出目录 |
| `-o, --output-dir` | 输出目录 |
| `-l, --log-file` | 日志文件名 |

---

### Step 3: 常规 DTU 分析

```bash
docker run --rm \
    -v /your/data:/data \
    kim0418/nondeg-det-pipeline:latest \
    Rscript /pipeline/analyse_DET_fifo_high_threshold_addpair_groupmean_cpm.R \
    -s Bombyx_mori,Apis_mellifera \
    --gtf-dir /data/Genome \
    --gene-dir /data/combined_counts/gene \
    --tx-dir /data/combined_counts/tx \
    -m /data/samples.csv \
    -o /data/DTU_results \
    --cpm-thresh 1 \
    --min-samples 3 \
    --fdr 0.05 \
    --logfc 1 \
    -w 4
```

**或使用物种列表文件：**

```bash
docker run --rm \
    -v /your/data:/data \
    kim0418/nondeg-det-pipeline:latest \
    Rscript /pipeline/analyse_DET_fifo_high_threshold_addpair_groupmean_cpm.R \
    --species-file /data/species_list.txt \
    --gtf-dir /data/Genome \
    --gene-dir /data/combined_counts/gene \
    --tx-dir /data/combined_counts/tx \
    -m /data/samples.csv \
    -o /data/DTU_results
```

**参数说明：**

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `-s, --species` | - | 物种名，逗号分隔 |
| `--species-file` | - | 物种列表文件 |
| `-g, --gtf-dir` | - | GTF 目录 [必需] |
| `--gene-dir` | - | 基因 counts 目录 [必需] |
| `--tx-dir` | - | 转录本 counts 目录 [必需] |
| `-m, --meta` | - | 样本信息 CSV [必需] |
| `-o, --output` | edgeR_DTU_results | 输出目录 |
| `--libsize-thresh` | 1e6 | 库大小阈值 |
| `--cpm-thresh` | 1 | CPM 阈值 |
| `--min-samples` | 3 | 最少表达样本数 |
| `--fdr` | 0.05 | FDR 阈值 |
| `--logfc` | 1 | log2FC 阈值 |
| `-w, --workers` | 4 | 并行进程数 |

**输出文件：**

- `*_DEG.tsv`：差异表达基因
- `*_DETx.tsv`：差异表达转录本
- `*_DTx_nonDEG.tsv`：**非差异基因的差异转录本**（核心结果）
- `*_allGeneStats.tsv`：完整基因统计
- `*_allTxStats.tsv`：完整转录本统计

---

### Step 4: 发育动态 DTU 分析

```bash
docker run --rm \
    -v /your/data:/data \
    kim0418/nondeg-det-pipeline:latest \
    Rscript /pipeline/edgeR_DTU_devDynamic_v2.6.R \
    -s Bombyx_mori \
    --gtf-dir /data/Genome \
    --gene-dir /data/combined_counts/gene \
    --tx-dir /data/combined_counts/tx \
    -m /data/samples.csv \
    -o /data/devDTU_results \
    --fdr 0.05 \
    --logfc 1 \
    --min-samples 2 \
    --min-age-levels 2 \
    -w 4
```

**参数说明：**

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `-s, --species` | - | 物种名，逗号分隔 |
| `--species-file` | - | 物种列表文件 |
| `-g, --gtf-dir` | - | GTF 目录 [必需] |
| `--gene-dir` | - | 基因 counts 目录 [必需] |
| `--tx-dir` | - | 转录本 counts 目录 [必需] |
| `-m, --meta` | - | 样本信息 CSV [必需] |
| `-o, --output` | edgeR_DTU_devDynamic | 输出目录 |
| `--libsize-thresh` | 1e6 | 库大小阈值 |
| `--fdr` | 0.05 | FDR 阈值 |
| `--logfc` | 1 | log2FC 阈值 (两组时) |
| `--min-samples` | 2 | 每个 Age 最少样本数 |
| `--min-age-levels` | 2 | 最少 Age 水平数 |
| `-w, --workers` | 4 | 并行进程数 |

**输出文件：**

- `devDTx_nonDEG_with_exons.tsv`：发育动态差异转录本（含外显子坐标）
- `DTx_nonDEG_with_exons.tsv`：其他非差异基因的差异转录本

---

## 📁 目录结构

```
nonDEG_DET_pipeline/
├── Dockerfile                                          # Docker 镜像定义
├── build_docker.sh                                     # 构建脚本（可选）
├── README.md                                           # 本文档
├── .dockerignore                                       # Docker 忽略文件
├── docker-compose.yml                                  # Docker Compose 配置（推荐）
├── featurecounts_baseontran.sh                         # 转录本层面计数
├── featurecounts_baseongene.sh                         # 基因层面计数
├── generate_combined_tables_gene.py                    # 合并基因计数
├── generate_combined_tables_tran.py                    # 合并转录本计数
├── analyse_DET_fifo_high_threshold_addpair_groupmean_cpm.R  # 常规 DTU
└── edgeR_DTU_devDynamic_v2.6.R                         # 发育动态 DTU
```

---

## 📝 输入文件格式

### 样本信息 CSV

必需列：`ScientificName`, `Run`, `Age`, `Tissue.1`, `LibraryLayout`

```csv
ScientificName,Run,Age,Tissue.1,LibraryLayout
Bombyx_mori,SRR123456,Larva,Fat_body,PAIRED
Bombyx_mori,SRR123457,Pupa,Silk_gland,SINGLE
```

### 物种列表文件

每行一个物种名：

```
Bombyx_mori
Apis_mellifera
Drosophila_melanogaster
```

---

## 🔧 高级用法

### 自定义 docker-compose.yml 模板

保存以下内容到你的工作目录：

```yaml
version: "3.9"

services:
  nondeg-det:
    image: kim0418/nondeg-det-pipeline:latest
    container_name: nondeg-pipeline
    volumes:
      # 修改为你的数据路径
      - /path/to/your/data:/data
      - /path/to/your/output:/output
    working_dir: /pipeline
    environment:
      - LC_ALL=C.UTF-8
      - LANG=C.UTF-8
    stdin_open: true
    tty: true
    command: /bin/bash
```

### 一键运行完整分析流程脚本

创建 `run_pipeline.sh`：

```bash
#!/bin/bash
set -e

DATA_DIR="/your/data"
IMAGE="kim0418/nondeg-det-pipeline:latest"

echo "=== Step 1: Gene-level counting ==="
docker run --rm -v ${DATA_DIR}:/data ${IMAGE} \
    bash /pipeline/featurecounts_baseongene.sh \
    -b /data/align_all -c /data/samples.csv \
    -g /data/Genome -o /data/FeatureCounts_gene

echo "=== Step 2: Transcript-level counting ==="
docker run --rm -v ${DATA_DIR}:/data ${IMAGE} \
    bash /pipeline/featurecounts_baseontran.sh \
    -b /data/align_all -c /data/samples.csv \
    -g /data/Genome -o /data/FeatureCounts_tx

echo "=== Step 3: Combine gene counts ==="
docker run --rm -v ${DATA_DIR}:/data ${IMAGE} \
    python3 /pipeline/generate_combined_tables_gene.py \
    -m /data/samples.csv -i /data/FeatureCounts_gene \
    -o /data/combined_counts/gene

echo "=== Step 4: Combine transcript counts ==="
docker run --rm -v ${DATA_DIR}:/data ${IMAGE} \
    python3 /pipeline/generate_combined_tables_tran.py \
    -m /data/samples.csv -i /data/FeatureCounts_tx \
    -o /data/combined_counts/tx

echo "=== Step 5: DTU analysis ==="
docker run --rm -v ${DATA_DIR}:/data ${IMAGE} \
    Rscript /pipeline/analyse_DET_fifo_high_threshold_addpair_groupmean_cpm.R \
    -s Bombyx_mori --gtf-dir /data/Genome \
    --gene-dir /data/combined_counts/gene \
    --tx-dir /data/combined_counts/tx \
    -m /data/samples.csv -o /data/DTU_results

echo "=== Pipeline completed! ==="
```

运行：

```bash
chmod +x run_pipeline.sh
./run_pipeline.sh
```

---

## 🐛 故障排查

### 1. 镜像拉取失败

```bash
# 检查网络连接
docker pull kim0418/nondeg-det-pipeline:latest

# 如果失败，尝试使用代理或配置镜像加速器
```

### 2. 权限问题

```bash
# 容器内生成的文件可能是 root 权限
# 解决方案：运行时指定用户
docker run --rm --user $(id -u):$(id -g) \
    -v /your/data:/data \
    kim0418/nondeg-det-pipeline:latest \
    bash /pipeline/featurecounts_baseongene.sh ...
```

### 3. 查看容器日志

```bash
# Docker Compose
docker compose logs -f

# Docker 命令
docker logs <container_id>
```

---

## 📞 联系方式

如有问题，请联系：jinshuo

**Docker Hub:** https://hub.docker.com/r/kim0418/nondeg-det-pipeline

---

## 📄 License

MIT License
