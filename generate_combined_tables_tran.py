#!/usr/bin/env python3
# ─────────────────────────────────────────────────────────────────────────────
# generate_combined_tables_tran.py
# 合并转录本层面 featureCounts 计数结果（支持命令行参数）
# ─────────────────────────────────────────────────────────────────────────────

import os
import argparse
import pandas as pd
import logging
from tqdm import tqdm

def setup_logging(log_file):
    """设置日志"""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s",
        handlers=[
            logging.FileHandler(log_file),
            logging.StreamHandler()
        ]
    )

def parse_args():
    """解析命令行参数"""
    parser = argparse.ArgumentParser(
        description="合并转录本层面 featureCounts 计数结果",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例:
  python3 %(prog)s -m samples.csv -i /data/FeatureCounts_tx -o /data/combined_counts/tx
  python3 %(prog)s --meta meta.csv --input-dir ./counts --output-dir ./combined
        """
    )
    
    parser.add_argument(
        "-m", "--meta",
        required=True,
        help="样本信息 CSV 文件 (含 ScientificName, Run 列)"
    )
    parser.add_argument(
        "-i", "--input-dir",
        required=True,
        help="featureCounts 输出目录 (含 <Run>.counts.txt)"
    )
    parser.add_argument(
        "-o", "--output-dir",
        required=True,
        help="输出目录 (生成 <species>_combined_counts.txt)"
    )
    parser.add_argument(
        "-l", "--log-file",
        default="combine_featurecounts_tran.log",
        help="日志文件名 (默认: combine_featurecounts_tran.log)"
    )
    parser.add_argument(
        "--id-column",
        default="Geneid",
        help="ID 列名 (默认: Geneid, 实际为 transcript_id)"
    )
    
    return parser.parse_args()

def main():
    args = parse_args()
    
    # 设置日志
    setup_logging(args.log_file)
    
    logging.info("=" * 60)
    logging.info("合并转录本层面 featureCounts 计数")
    logging.info("=" * 60)
    logging.info(f"样本信息文件: {args.meta}")
    logging.info(f"输入目录: {args.input_dir}")
    logging.info(f"输出目录: {args.output_dir}")
    logging.info(f"ID 列名: {args.id_column}")
    
    # 确保输出目录存在
    os.makedirs(args.output_dir, exist_ok=True)
    
    # 读取元数据表格
    logging.info("Reading metadata file...")
    metadata = pd.read_csv(args.meta)
    
    # 检查必需列
    required_cols = ["ScientificName", "Run"]
    for col in required_cols:
        if col not in metadata.columns:
            logging.error(f"缺少必需列: {col}")
            return 1
    
    # 按 ScientificName 分组，提取 Run 列
    logging.info("Grouping metadata by species...")
    species_to_runs = metadata.groupby("ScientificName")["Run"].apply(list).to_dict()
    logging.info(f"共有 {len(species_to_runs)} 个物种")
    
    # 初始化字典，存储每个物种的整合计数
    species_counts = {}
    
    # 遍历每个物种及其对应的 SRAID
    logging.info("Processing featureCounts files for each species...")
    for species, runs in tqdm(species_to_runs.items(), desc="Processing species"):
        combined_counts = None
        valid_runs = 0
        
        # 遍历每个 SRAID
        for run in tqdm(runs, desc=f"Processing {species}", leave=False):
            # 构建文件路径
            file_path = os.path.join(args.input_dir, f"{run}.counts.txt")
            
            # 检查文件是否存在
            if not os.path.exists(file_path):
                logging.warning(f"File not found: {file_path}")
                continue
            
            # 读取文件
            try:
                data = pd.read_csv(file_path, sep="\t", comment="#", header=0)
                
                # 检查 ID 列是否存在
                if args.id_column not in data.columns:
                    logging.error(f"Error processing {file_path}: '{args.id_column}' not in index")
                    continue
                
                # 提取 ID 列和最后一列（计数列）
                counts = data[[args.id_column, data.columns[-1]]]
                counts = counts.rename(columns={counts.columns[1]: run})
                
                # 合并到总表
                if combined_counts is None:
                    combined_counts = counts
                else:
                    combined_counts = pd.merge(combined_counts, counts, on=args.id_column, how="outer")
                
                valid_runs += 1
                
            except Exception as e:
                logging.error(f"Error processing {file_path}: {e}")
                continue
        
        # 将整合后的计数表存储到字典中
        if combined_counts is not None:
            species_counts[species] = combined_counts
            logging.info(f"Successfully processed {species} with {valid_runs}/{len(runs)} samples.")
        else:
            logging.warning(f"No valid data found for {species}.")
    
    # 保存每个物种的整合计数表
    logging.info("Saving combined counts tables...")
    for species, counts in tqdm(species_counts.items(), desc="Saving results"):
        output_file = os.path.join(args.output_dir, f"{species}_combined_counts.txt")
        counts.to_csv(output_file, sep="\t", index=False)
        logging.info(f"Saved {output_file}")
    
    logging.info("=" * 60)
    logging.info(f"All tasks completed! Processed {len(species_counts)} species.")
    logging.info("=" * 60)
    
    return 0

if __name__ == "__main__":
    exit(main())
