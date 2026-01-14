#!/bin/bash
# ─────────────────────────────────────────────────────────────────────────────
# 构建 nonDEG_DET Pipeline Docker 镜像
# ─────────────────────────────────────────────────────────────────────────────

set -e

IMAGE_NAME="nondeg-det-pipeline"
IMAGE_TAG="1.0"

echo "=========================================="
echo "Building Docker image: ${IMAGE_NAME}:${IMAGE_TAG}"
echo "=========================================="

# 获取脚本所在目录
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

# 构建镜像
docker build -t ${IMAGE_NAME}:${IMAGE_TAG} .

# 同时打上 latest 标签
docker tag ${IMAGE_NAME}:${IMAGE_TAG} ${IMAGE_NAME}:latest

echo ""
echo "=========================================="
echo "Build completed successfully!"
echo "=========================================="
echo ""
echo "镜像信息:"
docker images ${IMAGE_NAME}
echo ""
echo "使用方法:"
echo "  # 交互式进入容器"
echo "  docker run -it --rm -v /your/data:/data ${IMAGE_NAME}:latest"
echo ""
echo "  # 运行特定脚本"
echo "  docker run --rm -v /your/data:/data ${IMAGE_NAME}:latest bash /pipeline/featurecounts_baseontran.sh"
echo ""
