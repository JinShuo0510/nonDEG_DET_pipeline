#!/bin/bash
# ─────────────────────────────────────────────────────────────────────────────
# nonDEG_DET Pipeline 一键运行脚本
# 使用 Docker 镜像运行完整分析流程
# ─────────────────────────────────────────────────────────────────────────────

set -e

# ─────────────────────────────────────────────────────────────────────────────
# 配置参数（根据实际情况修改）
# ─────────────────────────────────────────────────────────────────────────────
DATA_DIR="/your/data"                           # 数据目录
IMAGE="kim0418/nondeg-det-pipeline:latest"      # Docker 镜像
SPECIES="Bombyx_mori"                           # 物种名（逗号分隔多个物种）
THREADS=12                                       # 每个任务线程数
PARALLEL=4                                       # 并行任务数

# ─────────────────────────────────────────────────────────────────────────────
# 检查数据目录
# ─────────────────────────────────────────────────────────────────────────────
if [[ ! -d "$DATA_DIR" ]]; then
    echo "错误: 数据目录不存在: $DATA_DIR"
    echo "请修改脚本中的 DATA_DIR 变量"
    exit 1
fi

echo "=========================================="
echo "nonDEG_DET Pipeline"
echo "=========================================="
echo "数据目录: $DATA_DIR"
echo "镜像:     $IMAGE"
echo "物种:     $SPECIES"
echo "=========================================="

# ─────────────────────────────────────────────────────────────────────────────
# Step 1: 基因层面计数
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "=== Step 1/5: Gene-level counting ==="
docker run --rm \
    -v ${DATA_DIR}:/data \
    ${IMAGE} \
    bash /pipeline/featurecounts_baseongene.sh \
    -b /data/align_all \
    -c /data/samples.csv \
    -g /data/Genome \
    -o /data/FeatureCounts_gene \
    -t ${THREADS} \
    -p ${PARALLEL}

# ─────────────────────────────────────────────────────────────────────────────
# Step 2: 转录本层面计数
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "=== Step 2/5: Transcript-level counting ==="
docker run --rm \
    -v ${DATA_DIR}:/data \
    ${IMAGE} \
    bash /pipeline/featurecounts_baseontran.sh \
    -b /data/align_all \
    -c /data/samples.csv \
    -g /data/Genome \
    -o /data/FeatureCounts_tx \
    -t ${THREADS} \
    -p ${PARALLEL}

# ─────────────────────────────────────────────────────────────────────────────
# Step 3: 合并基因计数
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "=== Step 3/5: Combine gene counts ==="
docker run --rm \
    -v ${DATA_DIR}:/data \
    ${IMAGE} \
    python3 /pipeline/generate_combined_tables_gene.py \
    -m /data/samples.csv \
    -i /data/FeatureCounts_gene \
    -o /data/combined_counts/gene

# ─────────────────────────────────────────────────────────────────────────────
# Step 4: 合并转录本计数
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "=== Step 4/5: Combine transcript counts ==="
docker run --rm \
    -v ${DATA_DIR}:/data \
    ${IMAGE} \
    python3 /pipeline/generate_combined_tables_tran.py \
    -m /data/samples.csv \
    -i /data/FeatureCounts_tx \
    -o /data/combined_counts/tx

# ─────────────────────────────────────────────────────────────────────────────
# Step 5: DTU 分析
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "=== Step 5/5: DTU analysis ==="
docker run --rm \
    -v ${DATA_DIR}:/data \
    ${IMAGE} \
    Rscript /pipeline/analyse_DET_fifo_high_threshold_addpair_groupmean_cpm.R \
    -s ${SPECIES} \
    --gtf-dir /data/Genome \
    --gene-dir /data/combined_counts/gene \
    --tx-dir /data/combined_counts/tx \
    -m /data/samples.csv \
    -o /data/DTU_results \
    --fdr 0.05 \
    --logfc 1 \
    -w 4

# ─────────────────────────────────────────────────────────────────────────────
# 完成
# ─────────────────────────────────────────────────────────────────────────────
echo ""
echo "=========================================="
echo "Pipeline completed successfully!"
echo "=========================================="
echo "Results location:"
echo "  - Gene counts:       ${DATA_DIR}/FeatureCounts_gene"
echo "  - Transcript counts: ${DATA_DIR}/FeatureCounts_tx"
echo "  - Combined counts:   ${DATA_DIR}/combined_counts"
echo "  - DTU results:       ${DATA_DIR}/DTU_results"
echo "=========================================="
