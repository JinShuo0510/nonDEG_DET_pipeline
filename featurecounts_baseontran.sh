#!/bin/bash
# ─────────────────────────────────────────────────────────────────────────────
# featurecounts_baseontran.sh
# 转录本层面 featureCounts 计数脚本（支持命令行参数）
# ─────────────────────────────────────────────────────────────────────────────

set -e

# ─────────────────────────────────────────────────────────────────────────────
# 帮助信息
# ─────────────────────────────────────────────────────────────────────────────
usage() {
    cat << EOF
Usage: $(basename "$0") [OPTIONS]

转录本层面 featureCounts 计数脚本

必需参数:
  -b, --bam-dir DIR       BAM 文件目录 (包含 *.sorted.bam)
  -c, --csv FILE          样本信息 CSV 文件 (含 ScientificName, Run, LibraryLayout 列)
  -g, --genome-dir DIR    基因组 GTF 目录 (含 <species>.gtf)
  -o, --output-dir DIR    输出目录

可选参数:
  -t, --threads NUM       每个 featureCounts 任务的线程数 (默认: 12)
  -p, --parallel NUM      并行任务数 (默认: 4)
  -h, --help              显示帮助信息

示例:
  $(basename "$0") -b /data/align_all -c samples.csv -g /data/Genome -o /data/FeatureCounts_tx
  $(basename "$0") --bam-dir /data/bam --csv meta.csv --genome-dir /data/gtf --output-dir /data/counts

EOF
    exit 1
}

# ─────────────────────────────────────────────────────────────────────────────
# 默认参数
# ─────────────────────────────────────────────────────────────────────────────
THREADS=12
PARALLEL_NUM=4
BAM_DIR=""
CSV_FILE=""
GENOME_DIR=""
OUTPUT_DIR=""

# ─────────────────────────────────────────────────────────────────────────────
# 解析命令行参数
# ─────────────────────────────────────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
    case $1 in
        -b|--bam-dir)
            BAM_DIR="$2"
            shift 2
            ;;
        -c|--csv)
            CSV_FILE="$2"
            shift 2
            ;;
        -g|--genome-dir)
            GENOME_DIR="$2"
            shift 2
            ;;
        -o|--output-dir)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        -t|--threads)
            THREADS="$2"
            shift 2
            ;;
        -p|--parallel)
            PARALLEL_NUM="$2"
            shift 2
            ;;
        -h|--help)
            usage
            ;;
        *)
            echo "错误: 未知参数 $1"
            usage
            ;;
    esac
done

# ─────────────────────────────────────────────────────────────────────────────
# 参数检查
# ─────────────────────────────────────────────────────────────────────────────
if [[ -z "$BAM_DIR" || -z "$CSV_FILE" || -z "$GENOME_DIR" || -z "$OUTPUT_DIR" ]]; then
    echo "错误: 缺少必需参数"
    usage
fi

if [[ ! -d "$BAM_DIR" ]]; then
    echo "错误: BAM 目录不存在: $BAM_DIR"
    exit 1
fi

if [[ ! -f "$CSV_FILE" ]]; then
    echo "错误: CSV 文件不存在: $CSV_FILE"
    exit 1
fi

if [[ ! -d "$GENOME_DIR" ]]; then
    echo "错误: 基因组目录不存在: $GENOME_DIR"
    exit 1
fi

# ─────────────────────────────────────────────────────────────────────────────
# 创建输出目录
# ─────────────────────────────────────────────────────────────────────────────
mkdir -p "$OUTPUT_DIR"

echo "=========================================="
echo "featureCounts 转录本计数"
echo "=========================================="
echo "BAM 目录:     $BAM_DIR"
echo "CSV 文件:     $CSV_FILE"
echo "基因组目录:   $GENOME_DIR"
echo "输出目录:     $OUTPUT_DIR"
echo "线程数:       $THREADS"
echo "并行任务数:   $PARALLEL_NUM"
echo "=========================================="

# ─────────────────────────────────────────────────────────────────────────────
# 读取 CSV 文件并存储为关联数组
# ─────────────────────────────────────────────────────────────────────────────
declare -A SRA_INFO
while IFS=, read -r ScientificName Run LibraryLayout; do
    # 跳过表头
    [[ "$Run" == "Run" ]] && continue
    SRA_INFO["$Run"]="$ScientificName,$LibraryLayout"
done < <(tail -n +2 "$CSV_FILE")

echo "已读取 ${#SRA_INFO[@]} 个样本信息"

# ─────────────────────────────────────────────────────────────────────────────
# 创建 FIFO 文件用于并发控制
# ─────────────────────────────────────────────────────────────────────────────
FIFO_FILE=$$.fifo
mkfifo $FIFO_FILE
exec 1000<>$FIFO_FILE
rm -rf $FIFO_FILE

# 初始化 FIFO
for ((idx=0; idx<$PARALLEL_NUM; idx++)); do
    echo >&1000
done

# ─────────────────────────────────────────────────────────────────────────────
# 遍历 BAM 文件
# ─────────────────────────────────────────────────────────────────────────────
PROCESSED=0
SKIPPED=0

for BAM_FILE in "$BAM_DIR"/*.sorted.bam; do
    # 检查是否有匹配的文件
    [[ ! -f "$BAM_FILE" ]] && continue
    
    # 提取 SRAID
    SRAID=$(basename "$BAM_FILE" .sorted.bam)
  
    # 检查 SRAID 是否在 CSV 文件中
    if [[ -n "${SRA_INFO[$SRAID]}" ]]; then
        IFS=, read -r ScientificName LibraryLayout <<< "${SRA_INFO[$SRAID]}"
        
        # 检查 GTF 文件是否存在
        GTF_FILE="$GENOME_DIR/$ScientificName.gtf"
        if [[ ! -f "$GTF_FILE" ]]; then
            echo "[WARN] GTF 文件不存在: $GTF_FILE, 跳过 $SRAID"
            ((SKIPPED++))
            continue
        fi
      
        # 根据 LibraryLayout 设置 featureCounts 参数
        if [[ "$LibraryLayout" == "PAIRED" ]]; then
            FEATURECOUNTS_CMD="featureCounts -T $THREADS -p -a $GTF_FILE -o $OUTPUT_DIR/$SRAID.counts.txt -g transcript_id $BAM_FILE"
        else
            FEATURECOUNTS_CMD="featureCounts -T $THREADS -a $GTF_FILE -o $OUTPUT_DIR/$SRAID.counts.txt -g transcript_id $BAM_FILE"
        fi
      
        # 输出日志信息
        echo "[INFO] Processing $SRAID ($ScientificName, $LibraryLayout)..."
      
        # 从 FIFO 中读取一个令牌（控制并发）
        read -u1000
      
        # 在子进程中执行 featureCounts 命令
        {
            eval "$FEATURECOUNTS_CMD" 2>&1 | while read line; do echo "[$SRAID] $line"; done
          
            # 检查命令是否成功
            if [[ ${PIPESTATUS[0]} -eq 0 ]]; then
                echo "[OK] Successfully processed $SRAID"
            else
                echo "[ERROR] Error processing $SRAID"
            fi
          
            # 向 FIFO 中写入一个令牌（释放一个并发槽）
            echo >&1000
        } &
        
        ((PROCESSED++))
    else
        echo "[SKIP] SRAID $SRAID not found in CSV file"
        ((SKIPPED++))
    fi
done

# ─────────────────────────────────────────────────────────────────────────────
# 等待所有子进程完成
# ─────────────────────────────────────────────────────────────────────────────
wait

# 关闭 FIFO
exec 1000>&-

echo "=========================================="
echo "处理完成!"
echo "成功: $PROCESSED"
echo "跳过: $SKIPPED"
echo "=========================================="
