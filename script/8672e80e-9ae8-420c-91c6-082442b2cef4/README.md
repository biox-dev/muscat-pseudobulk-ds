# muscat 伪 bulk（pseudobulk）聚合

输入一个 Seurat 单细胞对象（.rds），按「细胞类型 × 样本」聚合出伪 bulk count，做低质量细胞 / 低表达基因过滤，
把样本级表型协变量并入伪 bulk 的 `colData`，输出**伪 bulk 对象 rds** 与细胞数汇总表。下游的差异状态检验
（`pbDS` + 结果表 / 图）由独立脚本「muscat 伪bulk差异状态分析」完成，两脚本通过工作流用 `pb_rds` 相连。

## 一、输入数据要求

| 输入 | 格式 | 要求 |
| --- | --- | --- |
| `input_rds`（Seurat 对象） | `.rds`（Seurat v5 对象，含 `counts` layer） | `meta.data` 必须有**样本列**（如 `sample`）、**分组列**（如 `group`，case / ref 两水平）和**细胞类型列**（如 `celltype`）。同一份数据里每个样本只能属于一个分组。 |

本项目 `Mye2.rds`（37036 基因 × 59246 细胞）的 `meta.data` 关键列：

```
sample / orig.ident : HC001, HC002, ...            （100 个）
origid              : XDST05, XDST11, ...          （179 个，一个 sample 常对应 2 个 origid）
group               : HC / SCZ
celltype            : Mono_CD14, Mono_CD16, mDC
```

> 样本列的选择很重要：若表型文件的 ID 与 `origid` 对应，而 `sample` 的一个取值对应多个 `origid`，脚本会报
> 「一个取值对应多个表型 ID」并停止。此时把 `sample_col` 设为与表型 ID 一致的列（如 `origid`）即可
> （伪 bulk 的最小单位就是该列的一个取值）。

## 二、参数说明

| 参数（request_param 键） | 类型 | 说明 |
| --- | --- | --- |
| `input_rds` | 对象（FileSelect） | Seurat 对象的**文件 ID**，脚本从 `params$input_rds$path` 读路径。**不要传路径字符串。** |
| `assay` | 字符串 | count 所在 assay 名，默认 `RNA` |
| `sample_col` | 字符串 | `meta.data` 中的样本列名，默认 `sample` |
| `group_col` | 字符串 | `meta.data` 中的分组列名，默认 `group` |
| `cluster_col` | 字符串 | `meta.data` 中的细胞类型列名，默认 `celltype` |
| `ref_group` | 字符串 | 对照组取值，默认 `HC` |
| `case_group` | 字符串 | 实验组取值，默认 `SCZ` |
| `min_cells` | 数字 | 每个细胞类型 × 样本组合的最少细胞数（默认 10），不足的组合作废 |
| `min_samples` | 数字 | 对照组 / 实验组各需至少多少个合格样本（默认 3），否则该细胞类型不参与分析 |
| `min_count` | 数字 | 基因在所有伪 bulk 样本中的累计 count 下限（默认 10） |
| `keep_cols` | 数组（BaseSelect `mode: multiple`） | 伪 bulk 聚合的单位，多选，默认 `["cluster_id","sample_id"]`；可只选 `["sample_id"]`（跨细胞类型按样本合并，单 assay 矩阵）或只选 `["cluster_id"]`（组内按细胞类型合并，列 = 组） |
| `pheno_file` | 对象（FileSelect，可选） | 样本级表型表（tsv / csv）的**文件 ID**，如 `{"file": "2135988744455458816"}`；留空则不矫正 |
| `pheno_cols` | 字符串（可选） | 表型文件中要矫正的列名，**逗号分隔**，如 `sex,age`；留空则不矫正 |
| `pheno_id_col` | 字符串（可选） | 表型文件样本 ID 列名，留空取第一列（如 `origid`） |
| `pheno_match_col` | 字符串（可选） | `meta.data` 中与表型文件样本 ID 对应的列名，留空默认用 `sample_col` |

### 参数示例（可直接复制运行）

```json
{
  "input_rds": { "file": "2135642531969372160" },
  "assay": "RNA",
  "sample_col": "origid",
  "group_col": "group",
  "cluster_col": "celltype",
  "ref_group": "HC",
  "case_group": "SCZ",
  "min_cells": 10,
  "min_samples": 3,
  "min_count": 10,
  "pheno_file": { "file": "2135988744455458816" },
  "pheno_cols": "sex,age",
  "pheno_id_col": "origid",
  "pheno_match_col": "origid"
}
```

> 表型协变量说明：给出 `pheno_file` + `pheno_cols` 后，脚本按 `pheno_id_col`（表型文件样本 ID 列）与
> `meta.data` 的 `pheno_match_col` 列匹配样本，把选定表型列并入伪 bulk 的 `colData`（数值列中心化、字符列
> 转 factor），并把列名记进 `metadata(pb)$covariates`；协变量缺失的样本会被剔除。下游差异分析脚本读这份
> rds 后自动按这些列构造设计矩阵。

## 三、输出产物

| 产物 | 契约名 | 内容 |
| --- | --- | --- |
| `<analysis_name>_muscat_pb.rds` | `pb_rds` | 伪 bulk `SingleCellExperiment`（assay = 每个细胞类型一份 count 矩阵，列 = 样本）。`colData` 含 `sample_id`、`group_id` 与协变量列；`metadata` 含 `covariates`（协变量列名）、`ref_group`、`case_group`、`cluster_cell_summary`（每细胞类型细胞数与两组样本数）、`keep_cluster` |
| `<analysis_name>_muscat_pb_cell_summary.tsv` | `pb_cell_summary` | 过滤后的 `cluster`、`sample`、`n_cell`、`group` 明细 |
| `outputs.json` | — | 上述产物的登记信息 |

## 四、运行方式

### 1. 在节点里按表单跑（推荐）

在项目里选本脚本建分析节点，按表单填 `input_rds`（选 RDS 文件）、各列名与两组取值，然后运行。

### 2. 在工作流里跑

本脚本是工作流「muscat 伪bulk 差异状态分析流程」的第一个节点（`pb_rds` 输出连到下游差异分析脚本的
`pb_rds` 输入），在工作流表单里填本节点参数即可。

## 五、注意事项

- 需要 `Seurat`、`SingleCellExperiment`、`muscat`、`scrapper`、`dplyr`、`readr`、`jsonlite`（容器 `rocker-tidyverse-r-seurat` 已具备）。
- 对象较大（数十万细胞）时内存建议 ≥ 24GB；脚本读完对象会立刻释放非 counts layer。
- 若报「没有细胞类型同时满足 min_cells 与每组 min_samples 的要求」，降低 `min_cells` 或 `min_samples`。
- 报 `argument is of length zero` 类错误时，先检查 `params` 中是否缺键。
- `analysis_name` 不在 io_schema 中，由系统自动注入到 params.json（产物文件名前缀）；若为空脚本自动用
  `muscat_pb` 兜底。
