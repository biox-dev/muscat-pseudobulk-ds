# muscat 伪bulk差异状态分析（case vs ref）

输入上游「muscat 伪bulk聚合」脚本产出的伪 bulk SingleCellExperiment（.rds），用 muscat::pbDS 做 case_group vs ref_group 的差异状态（DS）检验（edgeR / limma-voom / limma-trend / DESeq2 四选一），设计矩阵按伪 bulk colData 中的协变量构造（`~ group_id + 协变量`，协变量来自 `metadata(pb)$covariates`）。输出全基因与显著差异结果表、每细胞类型汇总表，以及伪 bulk MDS、火山图、top 显著基因 logCPM 热图三张图。

## 一、输入数据要求

| 输入 | 格式 | 要求 |
| --- | --- | --- |
| `pb_rds`（伪 bulk 对象） | RDS（FileSelect，文件 ID） | 必须是「muscat 伪bulk聚合」脚本产出的伪 bulk SCE：assays 每个细胞类型一份 count 矩阵，colData 含 `sample_id` / `group_id` 及协变量列，`metadata(pb)$covariates` 记录协变量列名，`colnames(pb)` 与 colData 行一一对应。工作流中使用时由上游边自动传入。 |

## 二、参数说明

| 参数（request_param 键） | 类型 | 说明 |
| --- | --- | --- |
| `pb_rds` | 对象（FileSelect） | `{"file": "<上游伪 bulk rds 的文件 ID>"}`，不要传路径；脚本从 `params$pb_rds$path` 读文件。 |
| `method` | 字符串（下拉） | pbDS 检验方法：`edgeR` / `limma-voom` / `limma-trend` / `DESeq2`，默认 `edgeR`。 |
| `ref_group` | 字符串 | 对照组（分母）取值，默认 `HC`；必须是伪 bulk `group_id` 里的真实取值。 |
| `case_group` | 字符串 | 实验组（分子）取值，默认 `SCZ`；决定对比系数 `group_id<case_group>` 与 logFC 方向（logFC > 0 = 在 case 中上调）。 |
| `min_cells` | 数字 | 传给 pbDS 的 `min_cells`，细胞数不足的「细胞类型×样本」不参与检验，默认 10。 |
| `fdr_threshold` | 数字 | 显著判定用的 `p_adj.loc` 阈值，默认 0.05。 |
| `lfc_threshold` | 数字 | 显著判定用的 \|log2FC\| 阈值，默认 0.5。 |
| `top_n` | 数字 | 热图中每个细胞类型取最显著的基因数，默认 10。 |

### 参数示例（可直接复制运行）

```json
{
  "pb_rds": { "file": "2136370086070456320" },
  "method": "edgeR",
  "ref_group": "HC",
  "case_group": "SCZ",
  "min_cells": 10,
  "fdr_threshold": 0.05,
  "lfc_threshold": 0.5,
  "top_n": 10
}
```

> `pb_rds.file` 请替换为当前上游「muscat 伪bulk聚合」节点产物的文件 ID；`ref_group` / `case_group` 按当前数据的 `group_id` 取值替换。
> `analysis_name` 由系统自动注入 params.json（独立脚本 = 节点名），**不要**写进 request_param；脚本用 `params$analysis_name` 作产物文件名前缀。

## 三、输出产物

| 产物 | 契约名 | 内容 |
| --- | --- | --- |
| `<analysis_name>_muscat_ds_all.tsv` | `ds_all`（TABLE） | 全部基因×细胞类型结果，列：`gene` / `cluster_id` / `logFC` / `logCPM` / `F` / `p_val` / `p_adj.loc`（簇内校正）/ `p_adj.glb` / `coef` / `tested` / `significant`。 |
| `<analysis_name>_muscat_ds_sig.tsv` | `ds_sig`（TABLE） | 仅显著基因（`p_adj.loc < fdr_threshold` 且 \|logFC\| ≥ `lfc_threshold`），列同上。 |
| `<analysis_name>_muscat_ds_summary.tsv` | `ds_summary`（TABLE） | 每细胞类型统计：`cluster_id` / `n_gene_total` / `n_gene_tested` / `n_sig` / `n_up` / `n_down` / `min_p_adj` / `n_cell` / `n_sample_ref` / `n_sample_case` / `covariates`。 |
| `<analysis_name>_muscat_pb_mds.png` | `pb_mds_png`（FIGURE） | 伪 bulk MDS 图（样本按细胞类型分面）。 |
| `<analysis_name>_muscat_volcano.png` | `volcano_png`（FIGURE） | 各细胞类型火山图（logFC vs -log10(p)，显著标红）。 |
| `<analysis_name>_muscat_top_gene_heatmap.png` | `heatmap_png`（FIGURE） | 每簇 top_n 显著基因的伪 bulk logCPM z-score 热图；无显著基因时输出占位图。 |

## 四、运行方式

### 1. 在节点里按表单跑（推荐）

在项目里选本脚本创建分析节点：选上游伪 bulk rds、填 method / ref_group / case_group（其余用默认值），然后运行。

### 2. 用脚本 ID 直接建节点（Agent 调用方式）

```
create_analysis_node_script(
  script_id: "2136008542291759104",
  name: "<有意义的节点名，如 TC3伪bulk差异_SCZ_vs_HC>",
  request_param: <上面的参数示例>
)
run_analysis_node(analysis_node_id: "<上一步返回的 analysis_node_id>")
```

同一份伪 bulk 做多组比较 / 多方法比较时，每个比较各建一个节点并取不同 `name`，产物文件名互不覆盖。

## 五、注意事项

- `ref_group` / `case_group` 必须出现在伪 bulk 的 `group_id` 里，且 `group_id` 因子水平按 `c(ref, case)` 排列；logFC 方向恒为 case vs ref。
- 协变量不是本脚本参数：设计矩阵用的是 `metadata(pb)$covariates`（上游聚合脚本写入，如 sex、age）；colData 缺协变量列会直接报错，需回上游聚合节点改。
- 工作流里使用时 `pb_rds` 由上游「muscat 伪bulk聚合」节点通过边自动传入，本节点只需填其余参数。
- `method = DESeq2` 时脚本自动走 `contrast = makeContrasts(...)`，其余方法走 `coef` 下标；结果表列结构一致。
- 每个细胞类型至少需要 ref 与 case 各若干样本才能检验；细胞数过少的「细胞类型×样本」按 `min_cells` 剔除。
