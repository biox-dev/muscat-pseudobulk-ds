library(jsonlite)
library(dplyr)
library(ggplot2)
library(readr)
library(SingleCellExperiment)
library(SummarizedExperiment)
library(muscat)
library(edgeR)
library(limma)
library(ComplexHeatmap)

params <- fromJSON("params.json")
output_dir <- params$output_dir
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

ref_group <- params$ref_group
case_group <- params$case_group
fdr_thr <- params$fdr_threshold
lfc_thr <- params$lfc_threshold
name <- if (is.null(params$analysis_name)) "" else as.character(params$analysis_name)
if (!nzchar(name)) name <- "muscat_ds"

# 读伪 bulk 对象（上游「muscat 伪bulk聚合」脚本的产物）
pb <- readRDS(params$pb_rds$path)
pb$group_id <- factor(as.character(pb$group_id), levels = c(ref_group, case_group))
cov_names <- metadata(pb)$covariates
if (is.null(cov_names)) cov_names <- character(0)

# 伪 bulk 的 colData 与列名对齐（pbDS 用 colnames(pb) 取设计矩阵的行）
pb_cd <- as.data.frame(colData(pb))
pb_sid <- colnames(pb)
if (length(pb_sid) != nrow(pb_cd)) stop("伪 bulk 列名与 colData 行数不一致，无法匹配表型协变量")
pb_cd$.sid <- as.character(pb_sid)
cat("colData(pb) 列：", paste(colnames(pb_cd), collapse = ", "), "| 样本数：", length(pb_sid),
    "| 样本示例：", paste(head(pb_sid, 3), collapse = ", "), "\n")

# 设计矩阵：~ group_id + 协变量
miss_cov <- setdiff(cov_names, colnames(pb_cd))
if (length(miss_cov) > 0) stop(paste("伪 bulk 的 colData 缺少协变量列：", paste(miss_cov, collapse = ", ")))
if (length(cov_names) > 0) {
  design <- model.matrix(as.formula(paste("~ group_id +", paste(cov_names, collapse = " + "))), data = pb_cd)
} else {
  design <- model.matrix(~ group_id, data = pb_cd)
}
rownames(design) <- pb_cd$.sid
cat("设计矩阵列：", paste(colnames(design), collapse = ", "), "\n")

# 伪 bulk 差异状态检验（DESeq2 走 contrast 接口，其余走 coef 下标）
if (params$method == "DESeq2") {
  ct <- makeContrasts(contrasts = paste0("group_id", case_group), levels = design)
  ds <- pbDS(pb, method = params$method, design = design, contrast = ct, min_cells = params$min_cells, verbose = FALSE)
} else {
  coef_idx <- which(colnames(design) == paste0("group_id", case_group))
  ds <- pbDS(pb, method = params$method, design = design, coef = coef_idx, min_cells = params$min_cells, verbose = FALSE)
}

# 合并各细胞类型结果（resDS 要求 cell 级对象，失败时直接合并 pbDS 的结果表）
res <- tryCatch(
  resDS(pb, ds, bind = "row", frq = FALSE, cpm = FALSE, digits = Inf),
  error = function(e) {
    cat("resDS 失败（", conditionMessage(e), "），改为直接合并各细胞类型结果表\n")
    bind_rows(lapply(ds$table, bind_rows))
  })
res <- res %>% mutate(tested = !is.na(p_val), significant = tested & p_adj.loc < fdr_thr & abs(logFC) >= lfc_thr)
sig <- res %>% filter(significant)

# 结果表
all_path <- file.path(output_dir, paste0(name, "_muscat_ds_all.tsv"))
sig_path <- file.path(output_dir, paste0(name, "_muscat_ds_sig.tsv"))
sum_path <- file.path(output_dir, paste0(name, "_muscat_ds_summary.tsv"))
write_tsv(res, all_path, na = "")
write_tsv(sig, sig_path, na = "")

summary_tab <- res %>%
  group_by(cluster_id) %>%
  summarise(n_gene_total = n(), n_gene_tested = sum(tested), n_sig = sum(significant),
            n_up = sum(significant & logFC > 0), n_down = sum(significant & logFC < 0),
            min_p_adj = min(p_adj.loc, na.rm = TRUE), .groups = "drop")
samp_tab <- metadata(pb)$cluster_cell_summary
if (!is.null(samp_tab)) summary_tab <- left_join(summary_tab, as.data.frame(samp_tab), by = "cluster_id")
summary_tab <- arrange(summary_tab, cluster_id)
summary_tab$covariates <- if (length(cov_names) == 0) "none" else paste(cov_names, collapse = ";")
write_tsv(summary_tab, sum_path, na = "")

# 图 1：伪 bulk MDS
mds_path <- file.path(output_dir, paste0(name, "_muscat_pb_mds.png"))
ggsave(mds_path, pbMDS(pb), width = 8, height = 6, dpi = 150)

# 图 2：各细胞类型火山图
volc_path <- file.path(output_dir, paste0(name, "_muscat_volcano.png"))
volc_df <- res %>% filter(tested) %>% mutate(mlog10p = -log10(p_val + 1e-300))
p_volc <- ggplot(volc_df, aes(x = logFC, y = mlog10p, colour = significant)) +
  geom_point(size = 0.4) +
  facet_wrap(~ cluster_id) +
  scale_colour_manual(values = c(`FALSE` = "grey75", `TRUE` = "#D7263D")) +
  labs(x = paste0("log2 fold change (", case_group, " vs ", ref_group, ")"), y = "-log10(p)", colour = "significant") +
  theme_bw()
ggsave(volc_path, p_volc, width = 14, height = 10, dpi = 150)

# 图 3：每个细胞类型 top DS 基因的伪 bulk logCPM 热图
hm_path <- file.path(output_dir, paste0(name, "_muscat_top_gene_heatmap.png"))
if (nrow(sig) > 0) {
  top <- sig %>% group_by(cluster_id) %>% arrange(p_adj.loc) %>% slice_head(n = params$top_n) %>% ungroup()
  logcpm_list <- lapply(assays(pb), function(m) log2(sweep(m, 2, pmax(colSums(m), 1), "/") * 1e6 + 1))
  hm_rows <- list()
  row_cluster <- character(0)
  for (k in names(logcpm_list)) {
    genes_k <- intersect(top$gene[top$cluster_id == k], rownames(logcpm_list[[k]]))
    if (length(genes_k) == 0) next
    hm_rows[[k]] <- logcpm_list[[k]][genes_k, , drop = FALSE]
    row_cluster <- c(row_cluster, rep(k, length(genes_k)))
  }
  hm_mat <- do.call(rbind, hm_rows)
  hm_z <- t(scale(t(hm_mat)))
  hm_z[is.na(hm_z)] <- 0
  ha <- HeatmapAnnotation(group = factor(as.character(colData(pb)$group_id)))
  row_ha <- rowAnnotation(cluster = factor(row_cluster))
  png(hm_path, width = 1800, height = 1400, res = 120)
  draw(Heatmap(hm_z, name = "logCPM\nz-score", cluster_rows = FALSE, cluster_columns = TRUE,
               left_annotation = row_ha, top_annotation = ha, column_title = paste0("Top ", params$top_n, " DS genes per cluster")))
  invisible(dev.off())
} else {
  png(hm_path, width = 1200, height = 800, res = 120)
  plot.new()
  text(0.5, 0.5, "No significant gene at the chosen FDR / |logFC| thresholds")
  invisible(dev.off())
}

outputs <- list(
  ds_all = all_path,
  ds_sig = sig_path,
  ds_summary = sum_path,
  pb_mds_png = mds_path,
  volcano_png = volc_path,
  heatmap_png = hm_path
)
write_json(outputs, file.path(output_dir, "outputs.json"), auto_unbox = TRUE, pretty = TRUE)
cat("完成：", nrow(sig), "个显著基因（", length(unique(res$cluster_id)), "个细胞类型）\n")
