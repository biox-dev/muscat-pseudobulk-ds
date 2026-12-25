library(jsonlite)
library(dplyr)
library(readr)
library(SingleCellExperiment)
library(SummarizedExperiment)
library(GSVA)

params <- fromJSON("params.json")
output_dir <- params$output_dir
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
name <- if (is.null(params$analysis_name)) "" else as.character(params$analysis_name)
if (!nzchar(name)) name <- "gsva"

# 打分方法：gsva（默认）或 ssgsea
method <- if (is.null(params$method)) "" else as.character(params$method)
if (!nzchar(method)) method <- "gsva"
cat("打分方法:", method, "\n")

# 读伪 bulk SCE（每个细胞类型一个 assay）
pb <- readRDS(params$pb_rds$path)
an <- assayNames(pb)
an[is.na(an) | !nzchar(an)] <- "all"
assayNames(pb) <- an

# 读基因集文件：每行 “基因集名:gene1,gene2,...”
lines <- readLines(params$geneset_file$path, warn = FALSE)
lines <- trimws(lines[nzchar(trimws(lines))])
gene_sets <- list()
for (ln in lines) {
  set_name <- trimws(sub(":.*$", "", ln))
  genes <- trimws(strsplit(sub("^[^:]*:", "", ln), ",", fixed = TRUE)[[1]])
  genes <- unique(genes[nzchar(genes)])
  gene_sets[[set_name]] <- genes
}
cat("读到", length(gene_sets), "个基因集：\n")
for (s in names(gene_sets)) cat("  ", s, ":", length(gene_sets[[s]]), "个基因\n")

# 逐细胞类型打分（gsva / ssgsea）
score_mats <- list()
for (k in assayNames(pb)) {
  cnt <- assay(pb, k)
  lib <- colSums(cnt)
  logcpm <- log2(sweep(cnt, 2, pmax(lib, 1), "/") * 1e6 + 1)
  for (s in names(gene_sets)) {
    cat(k, "|", s, "匹配基因数:", sum(gene_sets[[s]] %in% rownames(logcpm)), "/",
        length(gene_sets[[s]]), "\n")
  }
  if (method == "gsva") {
    par <- gsvaParam(exprData = logcpm, geneSets = gene_sets, kcdf = "Gaussian",
                     minSize = 2, maxSize = 5000)
  } else {
    par <- ssgseaParam(exprData = logcpm, geneSets = gene_sets,
                       minSize = 2, maxSize = 5000, normalize = TRUE)
  }
  sc <- gsva(par, verbose = FALSE)
  score_mats[[k]] <- as.matrix(sc)
  cat("细胞类型", k, "打分完成：", nrow(sc), "个基因集 x", ncol(sc), "个样本\n")
}

# 长表：基因集 x 细胞类型 x 样本
sample_ids <- colnames(score_mats[[1]])
sample_group <- as.character(colData(pb)$group_id)
names(sample_group) <- rownames(colData(pb))
long_list <- list()
for (k in names(score_mats)) {
  m <- score_mats[[k]]
  long_list[[k]] <- data.frame(
    geneset = rep(rownames(m), times = ncol(m)),
    cluster = k,
    method = method,
    sample = rep(colnames(m), each = nrow(m)),
    group = rep(sample_group[colnames(m)], each = nrow(m)),
    score = as.vector(m),
    stringsAsFactors = FALSE)
}
scores_long <- do.call(rbind, long_list)
rownames(scores_long) <- NULL

# 宽表：基因集|细胞类型 为行，样本为列
wide_list <- lapply(names(score_mats), function(k) {
  m <- score_mats[[k]]
  rownames(m) <- paste(k, rownames(m), sep = "|")
  m
})
wide_mat <- do.call(rbind, wide_list)
scores_wide <- data.frame(geneset_cluster = rownames(wide_mat), wide_mat,
                          check.names = FALSE, stringsAsFactors = FALSE)

long_path <- file.path(output_dir, paste0(name, "_gsva_scores.tsv"))
wide_path <- file.path(output_dir, paste0(name, "_gsva_scores_wide.tsv"))
write_tsv(scores_long, long_path, na = "")
write_tsv(scores_wide, wide_path, na = "")

outputs <- list(
  gsva_scores = long_path,
  gsva_scores_wide = wide_path
)
write_json(outputs, file.path(output_dir, "outputs.json"), auto_unbox = TRUE, pretty = TRUE)
cat("完成：", nrow(scores_long), "行分数，", length(score_mats), "个细胞类型\n")
