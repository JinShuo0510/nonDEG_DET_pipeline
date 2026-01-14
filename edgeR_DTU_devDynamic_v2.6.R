#!/usr/bin/env Rscript
# ─────────────────────────────────────────────────────────────────────────────
# edgeR_DTU_devDynamic_v2.6.R
# 发育动态 DTU 分析：按 Age 检测动态差异转录本
# 输出：devDTx_nonDEG / DTx_nonDEG（含外显子坐标，支持命令行参数）
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(BiocParallel)
  library(optparse)
})

# ─────────────────────────────────────────────────────────────────────────────
# 命令行参数解析
# ─────────────────────────────────────────────────────────────────────────────
option_list <- list(
  make_option(c("-s", "--species"), type = "character", default = NULL,
              help = "物种名称，多个用逗号分隔 (如: Bombyx_mori,Apis_mellifera)"),
  make_option(c("--species-file"), type = "character", default = NULL,
              help = "物种列表文件 (每行一个物种名)"),
  make_option(c("-g", "--gtf-dir"), type = "character", default = NULL,
              help = "GTF 文件目录 [必需]"),
  make_option(c("--gene-dir"), type = "character", default = NULL,
              help = "基因层面 combined_counts 目录 [必需]"),
  make_option(c("--tx-dir"), type = "character", default = NULL,
              help = "转录本层面 combined_counts 目录 [必需]"),
  make_option(c("-m", "--meta"), type = "character", default = NULL,
              help = "样本信息 CSV 文件 [必需]"),
  make_option(c("-o", "--output"), type = "character", default = "edgeR_DTU_devDynamic",
              help = "输出目录 [默认: edgeR_DTU_devDynamic]"),
  make_option(c("--libsize-thresh"), type = "double", default = 1e6,
              help = "库大小过滤阈值 [默认: 1e6]"),
  make_option(c("--fdr"), type = "double", default = 0.05,
              help = "FDR 阈值 [默认: 0.05]"),
  make_option(c("--logfc"), type = "double", default = 1,
              help = "log2FC 阈值 (仅用于两组比较) [默认: 1]"),
  make_option(c("--min-samples"), type = "integer", default = 2,
              help = "每个 Age 水平最少样本数 [默认: 2]"),
  make_option(c("--min-age-levels"), type = "integer", default = 2,
              help = "最少 Age 水平数 [默认: 2]"),
  make_option(c("-w", "--workers"), type = "integer", default = 4,
              help = "并行工作进程数 [默认: 4]")
)

opt_parser <- OptionParser(
  usage = "Usage: %prog [options]",
  option_list = option_list,
  description = "\n发育动态 DTU 分析：按 Age 检测动态差异转录本\n输出 devDTx_nonDEG / DTx_nonDEG（含外显子坐标）",
  epilogue = "
示例:
  Rscript %prog -s Bombyx_mori --gtf-dir /data/Genome --gene-dir /data/counts/gene --tx-dir /data/counts/tx -m samples.csv -o results
  Rscript %prog --species-file species.txt --gtf-dir /data/Genome --gene-dir /data/gene --tx-dir /data/tx -m meta.csv
"
)

opt <- parse_args(opt_parser)

# ─────────────────────────────────────────────────────────────────────────────
# 参数验证
# ─────────────────────────────────────────────────────────────────────────────
if (is.null(opt$`gtf-dir`) || is.null(opt$`gene-dir`) || is.null(opt$`tx-dir`) || is.null(opt$meta)) {
  print_help(opt_parser)
  stop("错误: 缺少必需参数 (--gtf-dir, --gene-dir, --tx-dir, --meta)")
}

# 获取物种列表
if (!is.null(opt$species)) {
  species_list <- unlist(strsplit(opt$species, ","))
} else if (!is.null(opt$`species-file`)) {
  species_list <- readLines(opt$`species-file`)
} else {
  print_help(opt_parser)
  stop("错误: 需要指定 --species 或 --species-file")
}

# 赋值参数
gtf_dir         <- opt$`gtf-dir`
gene_cnt_dir    <- opt$`gene-dir`
tx_cnt_dir      <- opt$`tx-dir`
meta_file       <- opt$meta
output_root     <- opt$output
libsize_thresh  <- opt$`libsize-thresh`
fdr_cut         <- opt$fdr
logfc_cut       <- opt$logfc
min_samples_age <- opt$`min-samples`
min_age_levels  <- opt$`min-age-levels`
workers         <- opt$workers

message("=" %>% rep(60) %>% paste(collapse = ""))
message("发育动态 DTU 分析")
message("=" %>% rep(60) %>% paste(collapse = ""))
message("物种: ", paste(species_list, collapse = ", "))
message("GTF 目录: ", gtf_dir)
message("基因 counts 目录: ", gene_cnt_dir)
message("转录本 counts 目录: ", tx_cnt_dir)
message("样本信息: ", meta_file)
message("输出目录: ", output_root)
message("库大小阈值: ", libsize_thresh)
message("FDR 阈值: ", fdr_cut)
message("logFC 阈值: ", logfc_cut)
message("最少样本数/Age: ", min_samples_age)
message("最少 Age 水平数: ", min_age_levels)
message("并行进程数: ", workers)
message("=" %>% rep(60) %>% paste(collapse = ""))

# ─────────────────────────────────────────────────────────────────────────────
# 读取元数据，标准化组织名
# ─────────────────────────────────────────────────────────────────────────────
meta <- fread(meta_file)
setnames(meta, c("Run", "Age", "Tissue.1"), c("Sample", "Age", "Tissue"), skip_absent = TRUE)
meta[, `:=`(
  Age    = gsub("\\s+", "_", trimws(Age)),
  Tissue = gsub("\\s+", "_", trimws(Tissue))
)]
meta[Tissue %in% c("Pupa", "Egg"), Tissue := "Whole_body"]

# ─────────────────────────────────────────────────────────────────────────────
# tx2gene / tx_exons 提取工具
# ─────────────────────────────────────────────────────────────────────────────
tx2gene_cache <- new.env(parent = emptyenv())

build_tx2gene <- function(sp) {
  if (exists(sp, envir = tx2gene_cache)) return(get(sp, envir = tx2gene_cache))
  fn <- file.path(gtf_dir, paste0(sp, ".gtf"))
  gtf <- fread(cmd = paste("grep -v '^#'", shQuote(fn)), sep = "\t", header = FALSE,
               select = c(3L, 9L), col.names = c("feature", "attr"))
  gtf <- gtf[feature == "transcript"]
  extract <- function(x, k) sub(paste0('.*', k, ' "([^"]+)".*'), "\\1", x)
  dt <- unique(data.table(tx_id = extract(gtf$attr, "transcript_id"),
                          gene_id = extract(gtf$attr, "gene_id")))
  assign(sp, dt, envir = tx2gene_cache)
  dt
}

build_tx_exons <- function(sp) {
  fn <- file.path(gtf_dir, paste0(sp, ".gtf"))
  gtf <- fread(cmd = paste("grep -v '^#'", shQuote(fn)), sep = "\t", header = FALSE,
               col.names = c("chr", "src", "feature", "start", "end", "score", "strand", "phase", "attr"))
  gtf <- gtf[feature == "exon"]
  extract <- function(x, k) sub(paste0('.*', k, ' "([^"]+)".*'), "\\1", x)
  data.table(
    tx_id = extract(gtf$attr, "transcript_id"),
    exon_chr = gtf$chr,
    exon_start = gtf$start,
    exon_end = gtf$end
  )
}

# ─────────────────────────────────────────────────────────────────────────────
# voom+limma 动态检验
# ─────────────────────────────────────────────────────────────────────────────
analyse_dynamic <- function(y_dge, meta_sub, n_level) {
  Age <- factor(meta_sub$Age, levels = unique(meta_sub$Age))
  design_matrix <- model.matrix(~0 + Age)
  colnames(design_matrix) <- make.names(levels(Age))
  v <- voom(y_dge, design_matrix, plot = FALSE)
  fit <- lmFit(v, design_matrix)
  fit <- eBayes(fit)
  if (n_level == 2) {
    res <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
    as.data.table(res, keep.rownames = "id")[, .(id, logFC, FDR = adj.P.Val)]
  } else {
    res <- topTable(fit, number = Inf, sort.by = "none")
    as.data.table(res, keep.rownames = "id")[, .(id, F_stat = F, FDR = adj.P.Val)]
  }
}

# ─────────────────────────────────────────────────────────────────────────────
# 每个物种主流程
# ─────────────────────────────────────────────────────────────────────────────
process_species <- function(sp) {
  tryCatch({
    message(">>> Processing: ", sp)
    
    g_cnt <- fread(file.path(gene_cnt_dir, paste0(sp, "_combined_counts.txt")), data.table = FALSE)
    rownames(g_cnt) <- g_cnt[[1]]; g_cnt <- g_cnt[, -1]
    t_cnt <- fread(file.path(tx_cnt_dir, paste0(sp, "_combined_counts.txt")), data.table = FALSE)
    rownames(t_cnt) <- t_cnt[[1]]; t_cnt <- t_cnt[, -1]
    tx2gene <- build_tx2gene(sp)
    coords <- build_tx_exons(sp)
    
    for (tis in unique(meta$Tissue)) {
      meta_sub <- meta[Tissue == tis & Sample %in% colnames(g_cnt)]
      if (nrow(meta_sub) < min_samples_age) next
      libs <- colSums(g_cnt[, meta_sub$Sample, drop = FALSE])
      keep_samples <- names(libs)[libs >= libsize_thresh & is.finite(libs)]
      meta_sub <- meta_sub[Sample %in% keep_samples]
      if (nrow(meta_sub) < min_samples_age) next
      n_level <- length(unique(meta_sub$Age))
      if (n_level < min_age_levels) next
      
      g_mat <- g_cnt[, meta_sub$Sample, drop = FALSE]
      t_mat <- t_cnt[, meta_sub$Sample, drop = FALSE]
      
      y_g <- DGEList(counts = g_mat)
      y_g <- y_g[filterByExpr(y_g, group = meta_sub$Age), , keep.lib.sizes = FALSE]
      y_g <- calcNormFactors(y_g)
      g_res <- analyse_dynamic(y_g, meta_sub, n_level)
      
      y_tx <- DGEList(counts = t_mat,
                      genes = data.frame(gene_id = tx2gene$gene_id[match(rownames(t_mat), tx2gene$tx_id)]))
      y_tx <- y_tx[filterByExpr(y_tx, group = meta_sub$Age), , keep.lib.sizes = FALSE]
      y_tx <- calcNormFactors(y_tx)
      tx_res <- analyse_dynamic(y_tx, meta_sub, n_level)
      tx_res[, gene_id := y_tx$genes$gene_id[match(id, rownames(y_tx))]]
      
      stable_genes <- g_res[FDR >= fdr_cut, id]
      tx_nondeg_all <- tx_res[gene_id %in% stable_genes]
      
      if (n_level == 2) {
        sig    <- tx_nondeg_all[FDR < fdr_cut & abs(logFC) >= logfc_cut]
        nonsig <- tx_nondeg_all[!(FDR < fdr_cut & abs(logFC) >= logfc_cut)]
      } else {
        sig    <- tx_nondeg_all[FDR < fdr_cut]
        nonsig <- tx_nondeg_all[FDR >= fdr_cut]
      }
      
      dev_out <- merge(sig, coords, by.x = "id", by.y = "tx_id", allow.cartesian = TRUE)
      setorder(dev_out, FDR)
      
      other_out <- merge(nonsig, coords, by.x = "id", by.y = "tx_id", allow.cartesian = TRUE)
      setorder(other_out, FDR)
      
      outdir <- file.path(output_root, sp, tis)
      dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
      
      fwrite(dev_out,
             file = file.path(outdir, "devDTx_nonDEG_with_exons.tsv"),
             sep = "\t", quote = FALSE, row.names = FALSE)
      fwrite(other_out,
             file = file.path(outdir, "DTx_nonDEG_with_exons.tsv"),
             sep = "\t", quote = FALSE, row.names = FALSE)
      
      message(sprintf("    tissue %-12s | devDTx_nonDEG: %4d | other DTx_nonDEG: %4d",
                      tis, nrow(dev_out), nrow(other_out)))
    }
    
    message("    [OK] ", sp, " completed")
    
  }, error = function(e) {
    message("    [ERROR] ", sp, ": ", conditionMessage(e))
  })
}

# ─────────────────────────────────────────────────────────────────────────────
# 并行执行
# ─────────────────────────────────────────────────────────────────────────────
bplapply(species_list, process_species,
         BPPARAM = MulticoreParam(workers = workers))

message("=" %>% rep(60) %>% paste(collapse = ""))
message("★ 发育动态 DTU 分析完成")
message("=" %>% rep(60) %>% paste(collapse = ""))
