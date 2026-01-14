#!/usr/bin/env Rscript
# ─────────────────────────────────────────────────────────────────────────────
# analyse_DET_fifo_high_threshold_addpair_groupmean_cpm.R
# 常规 DTU 分析：Age / Tissue / Age-Tissue pair 两两比较
# 输出：DEG / DETx / DTx_nonDEG（支持命令行参数）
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
  make_option(c("-o", "--output"), type = "character", default = "edgeR_DTU_results",
              help = "输出目录 [默认: edgeR_DTU_results]"),
  make_option(c("--libsize-thresh"), type = "double", default = 1e6,
              help = "库大小过滤阈值 [默认: 1e6]"),
  make_option(c("--cpm-thresh"), type = "double", default = 1,
              help = "CPM 表达阈值 [默认: 1]"),
  make_option(c("--min-samples"), type = "integer", default = 3,
              help = "最少表达样本数 [默认: 3]"),
  make_option(c("--fdr"), type = "double", default = 0.05,
              help = "FDR 阈值 [默认: 0.05]"),
  make_option(c("--logfc"), type = "double", default = 1,
              help = "log2FC 阈值 [默认: 1]"),
  make_option(c("-w", "--workers"), type = "integer", default = 4,
              help = "并行工作进程数 [默认: 4]")
)

opt_parser <- OptionParser(
  usage = "Usage: %prog [options]",
  option_list = option_list,
  description = "\n常规 DTU 分析：Age / Tissue / Age-Tissue pair 两两比较\n输出 DEG / DETx / DTx_nonDEG",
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
gtf_dir          <- opt$`gtf-dir`
counts_gene_dir  <- opt$`gene-dir`
counts_tx_dir    <- opt$`tx-dir`
meta_file        <- opt$meta
output_root      <- opt$output
libsize_thresh   <- opt$`libsize-thresh`
cpm_thresh       <- opt$`cpm-thresh`
min_samples_expr <- opt$`min-samples`
fdr_cut          <- opt$fdr
logfc_cut        <- opt$logfc
workers          <- opt$workers

message("=" %>% rep(60) %>% paste(collapse = ""))
message("常规 DTU 分析")
message("=" %>% rep(60) %>% paste(collapse = ""))
message("物种: ", paste(species_list, collapse = ", "))
message("GTF 目录: ", gtf_dir)
message("基因 counts 目录: ", counts_gene_dir)
message("转录本 counts 目录: ", counts_tx_dir)
message("样本信息: ", meta_file)
message("输出目录: ", output_root)
message("库大小阈值: ", libsize_thresh)
message("CPM 阈值: ", cpm_thresh)
message("最少样本数: ", min_samples_expr)
message("FDR 阈值: ", fdr_cut)
message("logFC 阈值: ", logfc_cut)
message("并行进程数: ", workers)
message("=" %>% rep(60) %>% paste(collapse = ""))

# ─────────────────────────────────────────────────────────────────────────────
# 读取元数据
# ─────────────────────────────────────────────────────────────────────────────
meta <- fread(meta_file)
setnames(meta, c("Run", "Age", "Tissue.1"), c("Sample", "Age", "Tissue"), skip_absent = TRUE)
meta[, `:=`(Age    = gsub("\\s+", "_", trimws(Age)),
            Tissue = gsub("\\s+", "_", trimws(Tissue)))]

# ─────────────────────────────────────────────────────────────────────────────
# tx2gene 构建函数
# ─────────────────────────────────────────────────────────────────────────────
build_tx2gene <- function(sp) {
  f <- sprintf("%s_tx2gene.tsv", sp)
  if (file.exists(f))
    return(fread(f, col.names = c("tx_id", "gene_id"), data.table = FALSE))
  cmd <- sprintf("grep -v '^#' %s", shQuote(file.path(gtf_dir, sprintf("%s.gtf", sp))))
  gtf <- fread(cmd = cmd, sep = "\t", header = FALSE, select = c(3, 9),
               col.names = c("feature", "attr"))
  gtf <- gtf[feature == "transcript"]
  ext <- function(x, k) sub(sprintf(".*%s \"([^\"]+)\".*", k), "\\1", x)
  tx2gene <- unique(data.frame(tx_id  = ext(gtf$attr, "transcript_id"),
                               gene_id = ext(gtf$attr, "gene_id"),
                               stringsAsFactors = FALSE))
  fwrite(tx2gene, f, sep = "\t", quote = FALSE, col.names = FALSE)
  tx2gene
}

# ─────────────────────────────────────────────────────────────────────────────
# voom 分析函数
# ─────────────────────────────────────────────────────────────────────────────
run_voom <- function(y, meta_df, fac, tx2gene = NULL) {
  lv   <- levels(factor(meta_df[[fac]]))
  if (length(lv) < 2) return(list())
  
  dsgn <- model.matrix(~0 + factor(meta_df[[fac]], levels = lv))
  colnames(dsgn) <- make.names(lv)
  v    <- voom(y, dsgn, plot = FALSE)
  fit  <- lmFit(v, dsgn)
  
  cmb  <- combn(seq_along(lv), 2, simplify = FALSE)
  cnms <- sapply(cmb, function(i) paste(lv[i], collapse = "_vs_"))
  ctrs <- sapply(cmb, function(i) paste0(colnames(dsgn)[i[1]], "-", colnames(dsgn)[i[2]]))
  fit2 <- eBayes(contrasts.fit(fit, makeContrasts(contrasts = ctrs, levels = dsgn)))
  
  res <- lapply(seq_along(cnms), function(i) {
    dt <- as.data.table(topTable(fit2, coef = i, number = Inf,
                                 sort.by = "none", adjust.method = "BH"),
                        keep.rownames = "id")
    if (is.null(tx2gene)) {
      setnames(dt, "id", "gene_id")
    } else {
      setnames(dt, "id", "tx_id")
      dt[, gene_id := tx2gene$gene_id[match(tx_id, tx2gene$tx_id)]]
    }
    dt[, FDR := adj.P.Val]
    dt
  })
  names(res) <- cnms
  res
}

# ─────────────────────────────────────────────────────────────────────────────
# half-rule 判断函数
# ─────────────────────────────────────────────────────────────────────────────
half_ok <- function(mat, idx) rowSums(mat[, idx, drop = FALSE] > 1) >= ceiling(length(idx)/2)

# ─────────────────────────────────────────────────────────────────────────────
# 物种处理主函数
# ─────────────────────────────────────────────────────────────────────────────
process_species <- function(sp) {
  message("==> Processing: ", sp)
  
  tryCatch({
    # 读取计数矩阵
    g_cnt <- fread(file.path(counts_gene_dir, sprintf("%s_combined_counts.txt", sp)), data.table = FALSE)
    t_cnt <- fread(file.path(counts_tx_dir,   sprintf("%s_combined_counts.txt", sp)), data.table = FALSE)
    rownames(g_cnt) <- g_cnt[[1]]; g_cnt <- g_cnt[, -1]
    rownames(t_cnt) <- t_cnt[[1]]; t_cnt <- t_cnt[, -1]
    
    # 样本过滤
    sam <- intersect(colnames(g_cnt), meta$Sample)
    g_cnt <- g_cnt[, sam]; t_cnt <- t_cnt[, sam]
    sam <- setdiff(sam, names(which(colSums(g_cnt) < libsize_thresh)))
    g_cnt <- g_cnt[, sam]; t_cnt <- t_cnt[, sam]
    meta_sp <- meta[Sample %in% sam]
    meta_sp[, pair := paste(Age, Tissue, sep = "_")]
    
    # 基因 CPM 计算
    yg <- DGEList(counts = g_cnt)
    yg <- yg[rowSums(cpm(yg) > cpm_thresh) >= min_samples_expr, , keep.lib.sizes = FALSE]
    yg <- yg[filterByExpr(yg, group = meta_sp$Age), , keep.lib.sizes = FALSE]
    yg <- calcNormFactors(yg)
    cpm_gene <- cpm(yg)
    
    # 转录本 CPM 计算
    tx2gene <- build_tx2gene(sp)
    yt <- DGEList(counts = t_cnt,
                  genes = data.frame(gene_id = tx2gene$gene_id[match(rownames(t_cnt), tx2gene$tx_id)]))
    yt <- yt[rowSums(cpm(yt) > cpm_thresh) >= min_samples_expr, , keep.lib.sizes = FALSE]
    yt <- yt[filterByExpr(yt, group = meta_sp$Age), , keep.lib.sizes = FALSE]
    yt <- calcNormFactors(yt)
    cpm_tx <- cpm(yt)
    
    # 输出基因 CPM 矩阵
    out_combo <- file.path(output_root, "combined_gene_CPM", sp)
    dir.create(out_combo, recursive = TRUE, showWarnings = FALSE)
    save_matrix <- function(level_vec, tag) {
      dt <- data.table(gene_id = rownames(cpm_gene))
      for (lv in unique(level_vec)) {
        dt[, (lv) := rowMeans(cpm_gene[, level_vec == lv, drop = FALSE])]
      }
      fwrite(dt, file.path(out_combo, sprintf("gene_CPM_by_%s.tsv", tag)), sep = "\t", quote = FALSE)
    }
    save_matrix(meta_sp$Age,    "Age")
    save_matrix(meta_sp$Tissue, "Tissue")
    save_matrix(meta_sp$pair,   "Pair")
    
    # 差异分析
    gene_age <- run_voom(yg, meta_sp, "Age")
    gene_tis <- run_voom(yg, meta_sp, "Tissue")
    gene_pr  <- run_voom(yg, meta_sp, "pair")
    tx_age   <- run_voom(yt, meta_sp, "Age",    tx2gene)
    tx_tis   <- run_voom(yt, meta_sp, "Tissue", tx2gene)
    tx_pr    <- run_voom(yt, meta_sp, "pair",   tx2gene)
    
    facets <- list(
      Age    = list(gene_age,   tx_age),
      Tissue = list(gene_tis,   tx_tis),
      pair   = list(gene_pr,    tx_pr)
    )
    
    for (fac in names(facets)) {
      g_list <- facets[[fac]][[1]]
      t_list <- facets[[fac]][[2]]
      if (length(t_list) == 0) next
      
      for (con in names(t_list)) {
        comps <- strsplit(con, "_vs_")[[1]]
        idx1  <- which(meta_sp[[fac]] == comps[1])
        idx2  <- which(meta_sp[[fac]] == comps[2])
        
        # Gene 统计
        dt_g <- g_list[[con]]
        ok_g <- half_ok(cpm_gene, idx1) & half_ok(cpm_gene, idx2)
        dt_g <- dt_g[ok_g]
        dt_g[, MeanCPM_A := rowMeans(cpm_gene[gene_id, idx1, drop = FALSE])]
        dt_g[, MeanCPM_B := rowMeans(cpm_gene[gene_id, idx2, drop = FALSE])]
        
        # Tx 统计
        dt_tx <- t_list[[con]]
        ok_t  <- half_ok(cpm_tx, idx1) & half_ok(cpm_tx, idx2)
        dt_tx <- dt_tx[ok_t]
        dt_tx[, MeanCPM_A := rowMeans(cpm_tx[tx_id, idx1, drop = FALSE])]
        dt_tx[, MeanCPM_B := rowMeans(cpm_tx[tx_id, idx2, drop = FALSE])]
        
        # 完整统计输出
        outdir <- file.path(output_root, fac, sp)
        dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
        fwrite(dt_g,  file.path(outdir, sprintf("%s_allGeneStats.tsv", con)), sep = "\t", quote = FALSE)
        fwrite(dt_tx, file.path(outdir, sprintf("%s_allTxStats.tsv",  con)), sep = "\t", quote = FALSE)
        
        # 子集输出
        deg        <- dt_g[FDR < fdr_cut & abs(logFC) >= logfc_cut]
        detx       <- dt_tx[FDR < fdr_cut & abs(logFC) >= logfc_cut]
        dtx_nondeg <- detx[gene_id %in% dt_g[FDR >= fdr_cut, gene_id]]
        fwrite(deg,        file.path(outdir, sprintf("%s_DEG.tsv",        con)), sep = "\t", quote = FALSE)
        fwrite(detx,       file.path(outdir, sprintf("%s_DETx.tsv",       con)), sep = "\t", quote = FALSE)
        fwrite(dtx_nondeg, file.path(outdir, sprintf("%s_DTx_nonDEG.tsv", con)), sep = "\t", quote = FALSE)
        
        message(sprintf("    %s %s | DEG:%d | DETx:%d | DTx_nonDEG:%d",
                        fac, con, nrow(deg), nrow(detx), nrow(dtx_nondeg)))
      }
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
message("★ 常规 DTU 分析完成")
message("=" %>% rep(60) %>% paste(collapse = ""))
