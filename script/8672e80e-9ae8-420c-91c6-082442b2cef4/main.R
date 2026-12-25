library(jsonlite)
library(dplyr)
library(readr)
library(Seurat)
library(SingleCellExperiment)
library(SummarizedExperiment)
library(muscat)
library(scrapper)

params <- fromJSON("params.json")
output_dir <- params$output_dir
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

ref_group <- params$ref_group
case_group <- params$case_group
name <- if (is.null(params$analysis_name)) "" else as.character(params$analysis_name)
if (!nzchar(name)) name <- "muscat_pb"

# 伪 bulk 聚合单位（多选）：cluster_id / sample_id，可只选 sample_id 直接合并到样本
keep_cols <- as.character(params$keep_cols)
keep_cols <- keep_cols[keep_cols %in% c("cluster_id", "sample_id")]
if (length(keep_cols) == 0) {
  cat("keep_cols 为空，默认保留 cluster_id 与 sample_id\n")
  keep_cols <- c("cluster_id", "sample_id")
}
if ("cluster_id" %in% keep_cols && "sample_id" %in% keep_cols) {
  agg_by <- c("cluster_id", "sample_id")
} else if ("sample_id" %in% keep_cols) {
  agg_by <- "sample_id"
} else {
  agg_by <- c("cluster_id", "group_id")
}
cat("伪 bulk 聚合单位:", paste(agg_by, collapse = " + "), "\n")

# 表型协变量参数：表型文件路径与要矫正的表型列（逗号分隔）
pheno_path <- ""
if (!is.null(params$pheno_file) && is.list(params$pheno_file) && !is.null(params$pheno_file$path)) pheno_path <- as.character(params$pheno_file$path)
pheno_cols_raw <- if (is.null(params$pheno_cols)) "" else as.character(params$pheno_cols)
pheno_cols <- trimws(strsplit(pheno_cols_raw, "[,;]")[[1]])
pheno_cols <- pheno_cols[nzchar(pheno_cols)]
use_pheno <- nzchar(pheno_path) && length(pheno_cols) > 0

# 读 Seurat 对象：取原始 count 与 meta.data
obj <- readRDS(params$input_rds$path)
md <- obj@meta.data
counts_mat <- LayerData(obj, assay = params$assay, layer = "counts")
rm(obj)
invisible(gc())

# 每个 细胞类型 x 样本 的细胞数与所属分组
cell_tab <- as.data.frame(table(cluster = md[[params$cluster_col]], sample = md[[params$sample_col]]), stringsAsFactors = FALSE)
colnames(cell_tab) <- c("cluster", "sample", "n_cell")
sample_group <- unique(data.frame(sample = md[[params$sample_col]], group = md[[params$group_col]], stringsAsFactors = FALSE))
sample_group <- sample_group[sample_group$group %in% c(ref_group, case_group), ]

# 读取表型文件，按样本 ID 匹配出每个样本的协变量
cov_by_sample <- NULL
cov_names <- character(0)
if (use_pheno) {
  pheno <- tryCatch(read.delim(pheno_path, check.names = FALSE, stringsAsFactors = FALSE, quote = ""), error = function(e) NULL)
  if (is.null(pheno) || ncol(pheno) < 2) pheno <- read.csv(pheno_path, check.names = FALSE, stringsAsFactors = FALSE)
  id_col <- if (is.null(params$pheno_id_col) || !nzchar(params$pheno_id_col)) names(pheno)[1] else params$pheno_id_col
  match_col <- if (is.null(params$pheno_match_col) || !nzchar(params$pheno_match_col)) params$sample_col else params$pheno_match_col
  miss <- setdiff(c(id_col, pheno_cols), names(pheno))
  if (length(miss) > 0) stop(paste("表型文件缺少列：", paste(miss, collapse = ", ")))
  pheno_use <- pheno[, c(id_col, pheno_cols), drop = FALSE]
  colnames(pheno_use)[1] <- "link_id"
  pheno_use$link_id <- as.character(pheno_use$link_id)
  pheno_use <- pheno_use[!duplicated(pheno_use$link_id), , drop = FALSE]
  # 样本列 -> 匹配列 的对应关系（同一个样本必须只对应唯一 ID 与唯一表型）
  map_tab <- unique(data.frame(sample = as.character(md[[params$sample_col]]), link_id = as.character(md[[match_col]]), stringsAsFactors = FALSE))
  n_link_per_sample <- tapply(map_tab$link_id, map_tab$sample, function(x) length(unique(x)))
  multi <- names(n_link_per_sample)[n_link_per_sample > 1]
  if (length(multi) > 0) {
    stop(paste0("样本列 ", params$sample_col, " 的一个取值对应多个表型 ID（如 ", multi[1], " -> ",
                paste(unique(map_tab$link_id[map_tab$sample == multi[1]]), collapse = ", "),
                "），无法确定协变量；请把 sample_col 设为与表型 ID 一致的列（如 ", match_col, "）后重跑"))
  }
  cov_by_sample <- merge(map_tab, pheno_use, by = "link_id")
  cov_by_sample <- cov_by_sample[, c("sample", pheno_cols), drop = FALSE]
  # 数值型协变量中心化，字符型转 factor
  for (cn in pheno_cols) {
    if (is.numeric(cov_by_sample[[cn]])) {
      cov_by_sample[[cn]] <- cov_by_sample[[cn]] - mean(cov_by_sample[[cn]], na.rm = TRUE)
    } else {
      cov_by_sample[[cn]] <- factor(cov_by_sample[[cn]])
    }
  }
  cov_names <- pheno_cols
  n_match <- length(unique(cov_by_sample$sample))
  cat("表型文件匹配到", n_match, "个样本；矫正的表型列：", paste(cov_names, collapse = ", "), "\n")
  if (n_match == 0) stop(paste0("表型文件 ID 列（", id_col, "）与 meta.data 的 ", match_col, " 列没有匹配样本，请检查 pheno_id_col / pheno_match_col"))
  # 只保留协变量完整的样本
  cov_ok <- unique(cov_by_sample$sample[complete.cases(cov_by_sample[, cov_names, drop = FALSE])])
  sample_group <- sample_group[sample_group$sample %in% cov_ok, ]
  if (nrow(sample_group) == 0) stop("表型协变量完整的样本数为 0，无法继续")
}

cell_tab <- merge(cell_tab, sample_group, by = "sample")
cell_tab <- cell_tab[cell_tab$n_cell >= params$min_cells, ]

n_sample <- table(cell_tab$cluster, factor(cell_tab$group, levels = c(ref_group, case_group)))
keep_cluster <- rownames(n_sample)[n_sample[, ref_group] >= params$min_samples & n_sample[, case_group] >= params$min_samples]
if (length(keep_cluster) == 0) stop("没有细胞类型同时满足 min_cells 与每组 min_samples 的要求，请降低阈值")

# 只保留入选细胞类型 + 合格 样本x细胞类型 组合的细胞
key_keep <- paste(cell_tab$cluster, cell_tab$sample, sep = "\r")
key_cell <- paste(md[[params$cluster_col]], md[[params$sample_col]], sep = "\r")
keep_cell <- key_cell %in% key_keep & md[[params$cluster_col]] %in% keep_cluster
md <- md[keep_cell, ]
if (!all(keep_cell)) counts_mat <- counts_mat[, keep_cell]

# 细胞级 SCE（muscat 要求 cluster_id / sample_id / group_id）
sce <- SingleCellExperiment(
  assays = list(counts = counts_mat),
  colData = DataFrame(
    cluster_id = factor(as.character(md[[params$cluster_col]])),
    sample_id = factor(as.character(md[[params$sample_col]])),
    group_id = factor(as.character(md[[params$group_col]]), levels = c(ref_group, case_group))))
rm(counts_mat)
invisible(gc())

# remove low-quality cells
sce <- quickRnaQc.se(sce, subsets = list())
sce <- sce[, sce$keep]

# remove lowly expressed genes
sce <- sce[rowSums(counts(sce) > 1) >= 10, ]
dim(sce)

sce <- prepSCE(sce, kid = "cluster_id", sid = "sample_id", gid = "group_id", drop = TRUE)

# 伪 bulk 聚合（细胞类型 x 样本）并过滤低表达基因
pb <- aggregateData(sce, assay = "counts", fun = "sum", by = agg_by, verbose = FALSE)
gene_total <- Reduce(`+`, lapply(assays(pb), rowSums))
pb <- pb[gene_total >= params$min_count, ]

# 只按样本聚合（不含 cluster_id）时：单 assay 命名 all，并补回 muscat 丢掉的 sample_id / group_id / cluster_id
if (!"cluster_id" %in% agg_by) {
  assayNames(pb) <- rep("all", length(assays(pb)))
  pb$cluster_id <- factor("all")
  pb$sample_id <- factor(colnames(pb), levels = colnames(pb))
  sid_group <- unique(cell_tab[, c("sample", "group")])
  pb$group_id <- factor(sid_group$group[match(colnames(pb), sid_group$sample)], levels = c(ref_group, case_group))
  # 让下游 pbDS 仍按 cluster_id + sample_id 的 muscat 契约读取：补 agg_pars 与 n_cells
  metadata(pb)$agg_pars$by <- c("cluster_id", "sample_id")
  n_by_sample <- cell_tab %>% filter(cluster %in% keep_cluster) %>% group_by(sample) %>%
    summarise(n = sum(n_cell), .groups = "drop")
  nc_list <- lapply(colnames(pb), function(s) setNames(as.integer(n_by_sample$n[match(s, n_by_sample$sample)]), "all"))
  names(nc_list) <- colnames(pb)
  int_colData(pb)$n_cells <- nc_list
  cat("按样本聚合：单 assay 命名为 all，cluster_id = all，补回 sample_id / group_id\n")
}

# 样本级 colData 与伪 bulk 列名对齐：供下游脚本按 colnames(pb) 构造设计矩阵
pb_cd <- as.data.frame(colData(pb))
pb_sid <- colnames(pb)
if (length(pb_sid) != nrow(pb_cd)) stop("伪 bulk 列名与 colData 行数不一致，无法匹配表型协变量")
pb_cd$.sid <- as.character(pb_sid)
cat("colData(pb) 列：", paste(colnames(pb_cd), collapse = ", "), "| 样本数：", length(pb_sid),
    "| 样本示例：", paste(head(pb_sid, 3), collapse = ", "), "\n")

# 把协变量写进 colData(pb)，并把协变量列名记进 metadata(pb) 供下游脚本取用
if (length(cov_names) > 0 && "sample_id" %in% agg_by) {
  cov_add <- cov_by_sample[, c("sample", cov_names), drop = FALSE]
  colnames(cov_add)[1] <- ".sid"
  pb_cd2 <- left_join(pb_cd, cov_add, by = ".sid")
  if (anyNA(pb_cd2[, cov_names, drop = FALSE])) stop("伪 bulk 样本中存在缺失的表型协变量，请检查表型文件的样本覆盖情况")
  for (cn in cov_names) colData(pb)[[cn]] <- pb_cd2[[cn]]
}
metadata(pb)$covariates <- cov_names
metadata(pb)$ref_group <- ref_group
metadata(pb)$case_group <- case_group

# 每个细胞类型的细胞数与两组样本数（下游 summary 表用）
cluster_cell_summary <- cell_tab %>%
  filter(cluster %in% keep_cluster) %>%
  group_by(cluster_id = cluster) %>%
  summarise(n_cell = sum(n_cell), n_sample_ref = sum(group == ref_group), n_sample_case = sum(group == case_group), .groups = "drop")
metadata(pb)$cluster_cell_summary <- cluster_cell_summary
metadata(pb)$keep_cluster <- keep_cluster
metadata(pb)$keep_cols <- keep_cols

# 保存伪 bulk 对象
pb_path <- file.path(output_dir, paste0(name, "_muscat_pb.rds"))
saveRDS(pb, pb_path)

# 细胞数汇总表（过滤后的 细胞类型 x 样本）
cell_path <- file.path(output_dir, paste0(name, "_muscat_pb_cell_summary.tsv"))
write_tsv(cell_tab, cell_path, na = "")

outputs <- list(
  pb_rds = pb_path,
  pb_cell_summary = cell_path
)
write_json(outputs, file.path(output_dir, "outputs.json"), auto_unbox = TRUE, pretty = TRUE)
cat("完成：", length(keep_cluster), "个细胞类型，", length(pb_sid), "个样本，", nrow(pb), "个基因\n")
