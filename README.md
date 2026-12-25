# muscat 伪 bulk 差异状态分析流程（聚合 → 差异检验）

输入一个 Seurat 单细胞对象（.rds）与可选的样本级表型表：节点 1 按「细胞类型 × 样本」聚合伪 bulk count
（含 QC、低表达基因过滤、表型协变量并入）并输出**伪 bulk 对象 rds**；节点 2 读该 rds 用 muscat `pbDS`
做 case vs ref 的差异状态检验，输出结果表与 MDS / 火山图 / 热图。两个节点由 `pb_rds` 相连。

## 一、节点与数据流

| 顺序 | node_id | 脚本 | 模式 | 消费的输入句柄（来自哪里） | 主要产物 |
| --- | --- | --- | --- | --- | --- |
| 1 | `8672e80e-9ae8-420c-91c6-082442b2cef4_1` | muscat 伪bulk聚合 | 单次运行 | 无（全部参数由表单 / `nodes` 提供） | `pb_rds`（`<name>_muscat_pb.rds`）、`pb_cell_summary` |
| 2 | `6436fb7b-d2be-4fc8-906b-1d37df1874d1_1` | muscat 伪bulk差异状态分析 | 单次运行 | `pb_rds` ← 上游节点 1 的 `pb_rds` | `ds_all`、`ds_sig`、`ds_summary`、`pb_mds_png`、`volcano_png`、`heatmap_png` |
| 3 | `2070e387-fb1d-4879-829e-e1d67ea8e569_1` | GSVA 模块打分（伪bulk） | 单次运行 | `pb_rds` ← 上游节点 1 的 `pb_rds` | `gsva_scores`（基因集×细胞类型×样本 长表）、`gsva_scores_wide`（基因集|细胞类型 × 样本 宽表） |

> 说明：节点 2 的 `pb_rds` 由边自动传递，**不需要**写进 request_param。

## 二、输入数据要求

| 输入 | 格式 | 要求 |
| --- | --- | --- |
| Seurat 对象（节点 1 的 `input_rds`） | `.rds`（Seurat v5，含 `counts` layer） | `meta.data` 必须有样本列（如 `sample` 或 `origid`）、分组列（如 `group`，两组取值）与细胞类型列（如 `celltype`）；同一样本只能属于一个分组 |
| 表型表（节点 1 的 `pheno_file`，可选） | tsv / csv，首行表头 | 含样本 ID 列 + 表型列（如 `origid` / `sex` / `age`）；样本 ID 需与 `meta.data` 的 `pheno_match_col` 列取值一致 |

> 注意：若 `meta.data` 里「样本列的一个取值对应多个表型 ID」（如 `sample=HC001` 对应 2 个 `origid`），
> 脚本会报错停止；此时把 `sample_col` 设为与表型 ID 一致的列（如 `origid`），并让 `pheno_match_col` 与之相同。

## 三、参数说明

### 工作流级参数（`request_param` 顶层键）

本工作流没有 `node_type=input` 输入节点，**顶层不需要任何键**。

### 节点级参数（`request_param.nodes.<node_id>.<input_name>`）

节点 `8672e80e-9ae8-420c-91c6-082442b2cef4_1`（muscat 伪bulk聚合）：

| 参数键 | 类型 | 必填 | 说明 |
| --- | --- | --- | --- |
| `input_rds` | 对象（FileSelect） | 是 | `{"file": "<Seurat 对象文件 ID>"}`，文件 ID 不是路径 |
| `assay` | 字符串 | 否（默认 `RNA`） | count 所在 assay |
| `sample_col` | 字符串 | 否（默认 `sample`） | 样本列名；须与表型 ID 粒度一致 |
| `group_col` | 字符串 | 否（默认 `group`） | 分组列名 |
| `cluster_col` | 字符串 | 否（默认 `celltype`） | 细胞类型列名 |
| `ref_group` | 字符串 | 否（默认 `HC`） | 对照组取值 |
| `case_group` | 字符串 | 否（默认 `SCZ`） | 实验组取值 |
| `min_cells` | 数字 | 否（默认 10） | 细胞类型×样本 最少细胞数 |
| `min_samples` | 数字 | 否（默认 3） | 每组最少合格样本数 |
| `min_count` | 数字 | 否（默认 10） | 基因累计伪 bulk count 下限 |
| `pheno_file` | 对象（FileSelect） | 否 | `{"file": "<表型表文件 ID>"}`；不填则不矫正协变量 |
| `pheno_cols` | 字符串 | 否 | 要矫正的表型列，逗号分隔，如 `sex,age` |
| `pheno_id_col` | 字符串 | 否（默认第一列） | 表型表样本 ID 列名 |
| `pheno_match_col` | 字符串 | 否（默认同 `sample_col`） | `meta.data` 中与表型 ID 对应的列名 |

节点 `6436fb7b-d2be-4fc8-906b-1d37df1874d1_1`（muscat 伪bulk差异状态分析）：

| 参数键 | 类型 | 必填 | 说明 |
| --- | --- | --- | --- |
| `method` | 字符串（BaseSelect 填 value） | 否（默认 `edgeR`） | `edgeR` / `limma-voom` / `limma-trend` / `DESeq2` |
| `ref_group` | 字符串 | 否（默认 `HC`） | 对照组取值，须与伪 bulk 的 `group_id` 水平一致 |
| `case_group` | 字符串 | 否（默认 `SCZ`） | 实验组取值，决定 logFC 方向与对比系数 |
| `min_cells` | 数字 | 否（默认 10） | 传给 `pbDS` 的 min_cells |
| `fdr_threshold` | 数字 | 否（默认 0.05） | 显著性阈值（`p_adj.loc`） |
| `lfc_threshold` | 数字 | 否（默认 0.5） | 显著性阈值（`\|logFC\|`） |
| `top_n` | 数字 | 否（默认 10） | 热图每细胞类型展示的基因数 |

节点 `2070e387-fb1d-4879-829e-e1d67ea8e569_1`（GSVA 模块打分（伪bulk））：

| 参数键 | 类型 | 必填 | 说明 |
| --- | --- | --- | --- |
| `geneset_file` | 对象（FileSelect） | 是 | `{"file": "<基因集文件ID>"}`；每行一个基因集，格式 `基因集名:gene1,gene2,...`（冒号分隔名称与基因，基因间用逗号） |
| `method` | 字符串（BaseSelect 填 value） | 否（默认 `gsva`） | `gsva`（GSVA 核密度累积法，kcdf=Gaussian）/ `ssgsea`（秩次累积富集分，normalize=TRUE） |

> 该节点的 `pb_rds` 同样由上游节点 1 的 `pb_rds` 边自动传入，不需要写。

### 参数示例（可直接复制运行）

```json
{
  "nodes": {
    "8672e80e-9ae8-420c-91c6-082442b2cef4_1": {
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
    },
    "6436fb7b-d2be-4fc8-906b-1d37df1874d1_1": {
      "method": "edgeR",
      "ref_group": "HC",
      "case_group": "SCZ",
      "min_cells": 10,
      "fdr_threshold": 0.05,
      "lfc_threshold": 0.5,
      "top_n": 10
    },
    "2070e387-fb1d-4879-829e-e1d67ea8e569_1": {
      "geneset_file": { "file": "2136019024796979200" }
    }
  }
}
```

> 关键提醒：① 参数全部放在 `nodes.<node_id>` 下，`node_id` 必须照抄 DAG（含 UUID 与 `_1` 后缀）；
> ② `input_rds` / `pheno_file` / `geneset_file` 传 `{"file": "<文件ID>"}`，不是路径；
> ③ 节点 2、3 的 `pb_rds` 不要写，由上游节点自动传入；
> ④ `analysis_name` 不在任何脚本的 io_schema 中，由系统自动生成并注入 params.json（产物文件名前缀）。

## 四、输出产物

| 节点 | 产物句柄 | 文件 / 内容 |
| --- | --- | --- |
| `8672e80e-9ae8-420c-91c6-082442b2cef4_1` | `pb_rds` | `<analysis_name>_muscat_pb.rds`：伪 bulk SCE（`colData` 含 `sample_id`、`group_id`、协变量列；`metadata` 含 `covariates`、`cluster_cell_summary`） |
| `8672e80e-9ae8-420c-91c6-082442b2cef4_1` | `pb_cell_summary` | `<analysis_name>_muscat_pb_cell_summary.tsv`：过滤后 细胞类型×样本 细胞数 |
| `6436fb7b-d2be-4fc8-906b-1d37df1874d1_1` | `ds_all` | `<analysis_name>_muscat_ds_all.tsv`：全部（基因×细胞类型）检验结果 |
| `6436fb7b-d2be-4fc8-906b-1d37df1874d1_1` | `ds_sig` | `<analysis_name>_muscat_ds_sig.tsv`：显著行 |
| `6436fb7b-d2be-4fc8-906b-1d37df1874d1_1` | `ds_summary` | `<analysis_name>_muscat_ds_summary.tsv`：每细胞类型汇总 |
| `6436fb7b-d2be-4fc8-906b-1d37df1874d1_1` | `pb_mds_png` / `volcano_png` / `heatmap_png` | 伪 bulk MDS 图 / 分面火山图 / top DS 基因热图 |
| `2070e387-fb1d-4879-829e-e1d67ea8e569_1` | `gsva_scores` | `<analysis_name>_gsva_scores.tsv`：长表，列 `geneset`、`cluster`、`sample`、`group`、`score` |
| `2070e387-fb1d-4879-829e-e1d67ea8e569_1` | `gsva_scores_wide` | `<analysis_name>_gsva_scores_wide.tsv`：宽表，`geneset_cluster`（`<细胞类型>\|<基因集>`）+ 每个样本一列的 ssGSEA 分数 |

## 五、运行方式

### 1. 用工作流 ID 直接跑（Agent 调用方式）

```
create_analysis_workflow(
  workflow_id: "<本工作流 ID>",
  analysis_name: "Mye2 伪bulk差异状态分析_SCZ_vs_HC",
  request_param: <上面的参数示例>
)  →  得到 analysis_id
run_analysis_workflow(analysis_id: "<上一步返回的 analysis_id>")
```

- 首次运行：`create_analysis_workflow` 只创建分析运行（不运行），再用 `run_analysis_workflow` 提交；
- 改参数重跑：`update_analysis_workflow(analysis_id, request_param=完整参数)` 后再 `run_analysis_workflow`；
- 参数不变只想重跑：`run_analysis_workflow(analysis_id, cache_type: 1)`。

### 2. 在页面里按表单跑

在项目里打开本工作流，填写两个节点的未连接参数（节点 2 的 `pb_rds` 由上游连接，无需填写）后提交运行。

## 六、注意事项

- 容器依赖：`rocker-tidyverse-r-seurat`，需要 `Seurat`、`muscat`、`edgeR`、`limma`、`ComplexHeatmap`、`scrapper`、`DESeq2`（仅 `method=DESeq2` 时需要）。
- 节点 1 读入数十万细胞的 Seurat 对象，内存建议 ≥ 24GB；节点 1 完成后节点 2 只读伪 bulk rds，很快。
- 伪 bulk 的最小单位是 `sample_col` 的取值，`min_cells` / `min_samples` 不满足时细胞类型会被整体剔除，报「没有细胞类型同时满足…」时降低阈值。
- 节点 2 若某细胞类型样本量不足以拟合含协变量的设计矩阵（自由度不够），该细胞类型会被 `pbDS` 跳过，结果表里就没有它的行。
- `analysis_name`（产物文件名前缀）不在任何脚本的 io_schema 中，由系统自动生成并注入 params.json；脚本侧若读到空值会各自兜底（节点 1 `muscat_pb`、节点 2 `muscat_ds`、节点 3 `gsva`），不影响结果内容。
- 节点 3（GSVA）依赖 `GSVA`（容器已装 GSVA 3.0.11，走新版接口 `gsva(ssgseaParam(...))`；需系统库 `libmagick++-dev` 与 `cmake`）。同时对每个细胞类型 assay 的伪 bulk logCPM 单独打分，输出长表 + 宽表，不出图不做检验。
- 基因集里不在伪 bulk rownames 的基因会被自动忽略，日志会打印每个 细胞类型×基因集 的「匹配基因数」；匹配数 < 2 的基因集被跳过。