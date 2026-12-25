library(jsonlite)
library(dplyr)
library(readr)
library(limma)
library(ggplot2)

params <- fromJSON("params.json")
output_dir <- params$output_dir
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

name <- if (is.null(params$analysis_name)) "" else as.character(params$analysis_name)
if (!nzchar(name)) name <- "gsva_limma"
name <- gsub(" ", "_", name)
ref_group <- if (is.null(params$ref_group)) "HC" else as.character(params$ref_group)
case_group <- if (is.null(params$case_group)) "SCZ" else as.character(params$case_group)
p_thr <- if (is.null(params$p_threshold)) 0.05 else as.numeric(params$p_threshold)
lfc_thr <- if (is.null(params$lfc_threshold)) 0 else as.numeric(params$lfc_threshold)

# 读 GSVA 分数长表
scores <- read_tsv(params$gsva_scores$path, show_col_types = FALSE)
scores$sample <- as.character(scores$sample)

# 打分方法：优先取分数表里的 method 列（上游 GSVA 节点写入），缺列时按 gsva 兜底
method_used <- if ("method" %in% colnames(scores)) as.character(scores$method[1]) else ""
if (is.na(method_used) || !nzchar(method_used)) method_used <- "gsva"
method_label <- if (method_used == "ssgsea") "ssGSEA" else "GSVA"
cat("打分方法：", method_used, "（图中标签 ", method_label, "）\n", sep = "")
cat("分数表", nrow(scores), "行；基因集：", paste(unique(scores$geneset), collapse = ", "),
    "；细胞类型：", paste(unique(scores$cluster), collapse = ", "), "\n")

# 可选协变量：从共享表型文件取样本级表型
cov_cols <- character(0)
if (!is.null(params$pheno_cols) && nzchar(as.character(params$pheno_cols))) {
  cov_cols <- trimws(strsplit(as.character(params$pheno_cols), ",")[[1]])
  cov_cols <- cov_cols[nzchar(cov_cols)]
}
cov_df <- NULL
if (length(cov_cols) > 0) {
  if (is.null(params$pheno_file) || is.null(params$pheno_file$path)) stop("给了 pheno_cols 但没有 pheno_file")
  ph_path <- params$pheno_file$path
  ph_sep <- if (grepl("\t", readLines(ph_path, n = 1))) "\t" else ","
  ph <- read.table(ph_path, header = TRUE, sep = ph_sep, check.names = FALSE, stringsAsFactors = FALSE)
  id_col <- if (is.null(params$pheno_id_col) || !nzchar(as.character(params$pheno_id_col))) {
    colnames(ph)[1]
  } else {
    as.character(params$pheno_id_col)
  }
  miss <- setdiff(c(id_col, cov_cols), colnames(ph))
  if (length(miss) > 0) stop("表型文件里没有列：", paste(miss, collapse = ","),
                             "（可用：", paste(colnames(ph), collapse = ","), "）")
  cov_df <- ph[, c(id_col, cov_cols), drop = FALSE]
  cov_df$sample <- as.character(cov_df[[id_col]])
  cov_df <- cov_df[, c("sample", cov_cols), drop = FALSE]
  cat("矫正的表型列：", paste(cov_cols, collapse = ", "), "；表型文件", nrow(cov_df), "个样本\n")
}

# 逐 基因集 x 细胞类型 用 limma 做 case vs ref
res_list <- list()
for (gs in unique(scores$geneset)) {
  for (cl in unique(scores$cluster)) {
    d <- scores[scores$geneset == gs & scores$cluster == cl, , drop = FALSE]
    d <- d[d$group %in% c(ref_group, case_group), , drop = FALSE]
    if (length(cov_cols) > 0) d <- left_join(d, cov_df, by = "sample")
    d <- d[complete.cases(d[, c("score", cov_cols), drop = FALSE]), , drop = FALSE]
    if (sum(d$group == ref_group) < 2 || sum(d$group == case_group) < 2) {
      cat("跳过", gs, "|", cl, "：样本不足\n")
      next
    }
    d$group <- factor(as.character(d$group), levels = c(ref_group, case_group))
    design <- if (length(cov_cols) > 0) {
      model.matrix(as.formula(paste("~ group +", paste(cov_cols, collapse = " + "))), data = d)
    } else {
      model.matrix(~ group, data = d)
    }
    y <- matrix(d$score, nrow = 1, dimnames = list(paste(cl, gs, sep = "|"), d$sample))
    fit <- eBayes(lmFit(y, design))
    tt <- topTable(fit, coef = paste0("group", case_group), number = Inf, sort.by = "none")
    res_list[[length(res_list) + 1]] <- data.frame(
      geneset = gs, cluster = cl,
      n_ref = sum(d$group == ref_group), n_case = sum(d$group == case_group),
      logFC = tt$logFC, AveExpr = tt$AveExpr, t = tt$t,
      p_val = tt$P.Value, p_adj = tt$adj.P.Val, stringsAsFactors = FALSE)
  }
}
res <- bind_rows(res_list)
res$significant <- res$p_adj < p_thr & abs(res$logFC) >= lfc_thr
res <- res %>% arrange(p_adj)

diff_path <- file.path(output_dir, paste0(name, "_gsva_limma_diff.tsv"))
write_tsv(res, diff_path, na = "")
cat("limma 结果：\n")
print(as.data.frame(res[, c("geneset", "cluster", "logFC", "p_val", "p_adj", "significant")]))

# 箱线图：行=基因集、列=细胞类型，标注 limma p.adj
bp <- scores[scores$group %in% c(ref_group, case_group), , drop = FALSE]
bp$group <- factor(as.character(bp$group), levels = c(ref_group, case_group))
ymax <- bp %>% group_by(geneset, cluster) %>%
  summarise(y = max(score, na.rm = TRUE) * 1.06, .groups = "drop")
lab <- res %>% mutate(label = sprintf("limma p.adj = %.2g", p_adj)) %>%
  left_join(ymax, by = c("geneset", "cluster"))

p <- ggplot(bp, aes(x = group, y = score, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 0.5, alpha = 0.5) +
  geom_text(data = lab, aes(x = 1.5, y = y, label = label), inherit.aes = FALSE, size = 3) +
  facet_grid(geneset ~ cluster, scales = "free_y") +
  scale_fill_manual(values = setNames(c("#4C72B0", "#D7263D"), c(ref_group, case_group))) +
  labs(x = NULL, y = paste0(method_label, " score"), fill = "group",
       title = paste0(method_label, " module score: ", case_group, " vs ", ref_group)) +
  theme_bw() + theme(panel.grid = element_blank())

plot_path <- file.path(output_dir, paste0(name, "_gsva_limma_boxplot.png"))
ggsave(plot_path, p, width = 3.5 * length(unique(bp$cluster)) + 1.5,
       height = 3 * length(unique(bp$geneset)) + 1.2, dpi = 150)

outputs <- list(
  gsva_limma_diff = diff_path,
  gsva_limma_boxplot_png = plot_path
)
write_json(outputs, file.path(output_dir, "outputs.json"), auto_unbox = TRUE, pretty = TRUE)
cat("完成：", nrow(res), "个 基因集x细胞类型 检验，显著", sum(res$significant), "个\n")
