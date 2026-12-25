# GSVA 模块打分（伪bulk，基因集 × 样本）

输入上游「muscat 伪bulk聚合」脚本产出的伪 bulk SCE（rds）与一个多基因集文件，对每个细胞类型（assay）的
伪 bulk logCPM 矩阵用 GSVA 的 **ssGSEA** 算法打分，输出「基因集 × 样本」的分数表。本脚本只出分数表，
不做统计检验、不出图。

## 一、输入数据要求

| 输入 | 格式 | 要求 |
| --- | --- | --- |
| `pb_rds`（伪 bulk 对象） | `.rds`（SingleCellExperiment） | 每个细胞类型一个 assay（assay 名 = 细胞类型），assay 为 count 矩阵（基因 × 样本），`colData` 行名与 assay 列名一致（样本 ID），含 `group_id` 列 |
| `geneset_file`（基因集文件） | 纯文本，每行一个基因集 | 格式 `基因集名:gene1,gene2,...`：冒号前是基因集名，冒号后是**逗号分隔**的基因名（HGNC symbol，需与伪 bulk 的 rownames 一致）。可含任意多个基因集。 |

基因集文件示例（本项目 `geneset.txt`）：

```
response_to_type_I_interferon:ADAR,CR2,UBE2K,IFI27,IFIT1,...
response_to_type_II_interferon:ACTG1,AIF1,FASLG,AQP4,...
```

## 二、参数说明

| 参数（request_param 键） | 类型 | 必填 | 说明 |
| --- | --- | --- | --- |
| `pb_rds` | 对象（FileSelect） | 是 | `{"file": "<伪 bulk rds 的文件ID>"}`，脚本从 `params$pb_rds$path` 读路径。工作流里由上游节点通过边自动传入，不需要手填。 |
| `geneset_file` | 对象（FileSelect） | 是 | `{"file": "<基因集文件ID>"}`，脚本从 `params$geneset_file$path` 读路径 |
| `method` | 字符串（BaseSelect 填 value） | 否（默认 `gsva`） | `gsva`（GSVA 核密度累积法，kcdf=Gaussian）/ `ssgsea`（秩次累积富集分，normalize=TRUE） |

### 参数示例（可直接复制运行）

```json
{
  "pb_rds": { "file": "2136014932943048704" },
  "geneset_file": { "file": "2136019024796979200" },
  "method": "gsva"
}
```

> 关键提醒：两个 FileSelect 都要写成对象 `{"file": "<文件ID>"}`（文件 ID，不是路径）。
> `analysis_name` 不在 io_schema 中，由系统自动注入到 params.json（产物文件名前缀）；若为空，
> 脚本自动用 `gsva` 作前缀。

## 三、输出产物

| 产物 | 契约名 | 内容 |
| --- | --- | --- |
| `<analysis_name>_gsva_scores.tsv` | `gsva_scores` | 长表，列：`geneset`、`cluster`、`method`、`sample`、`group`、`score`（每 基因集×细胞类型×样本 一行；`method` 记录实际打分方法 `gsva` / `ssgsea`） |
| `<analysis_name>_gsva_scores_wide.tsv` | `gsva_scores_wide` | 宽表，第一列 `geneset_cluster`（`<细胞类型>|<基因集>`），其余每列一个样本的 ssGSEA 分数 |
| `outputs.json` | — | 上述两个表格的登记信息 |

## 四、运行方式

### 1. 在节点里按表单跑（推荐）

在项目里选本脚本建分析节点，选伪 bulk rds 与基因集文件，然后运行。

### 2. 用脚本 ID 直接建节点（Agent 调用方式）

```
create_analysis_node_script(
  script_id: "<脚本 ID>",
  name: "Mye2 伪bulk GSVA 模块打分",
  request_param: <上面的参数示例>
)
run_analysis_node(analysis_node_id: "<上一步返回的 analysis_node_id>")
```

## 五、注意事项

- 打分算法由 `method` 选择，输入都是每个细胞类型 assay 的 **logCPM**（`log2(count/lib*1e6 + 1)`）：
  - `method = "gsva"`（默认）：`gsva(gsvaParam(exprData = logcpm, geneSets = gene_sets, kcdf = "Gaussian", minSize = 2, maxSize = 5000))`
    —— 对每个样本估核密度、按累积密度给基因排序，再看基因集内/外基因的随机游走最大偏差；
  - `method = "ssgsea"`：`gsva(ssgseaParam(exprData = logcpm, geneSets = gene_sets, minSize = 2, maxSize = 5000, normalize = TRUE))`
    —— 按样本内表达秩次构造加权累积游走，`normalize = TRUE` 做跨样本归一化。
- 基因集里未出现在伪 bulk 的 rownames 的基因会被自动忽略，日志会打印每个 细胞类型×基因集 的匹配基因数；
  匹配数 < 2 的基因集会被跳过（GSVA 需要至少 minSize 个基因，脚本里 `minSize = 2`）。
- 依赖：`GSVA`（本容器已装 GSVA 3.0.11，走 `ssgseaParam()` 参数对象接口）、
  `SingleCellExperiment`、`SummarizedExperiment`、`dplyr`、`readr`、`jsonlite`。
- 分数只反映「基因集内基因在该样本中的相对富集程度」，跨基因集比较要注意基因集大小差异；
  需要 p 值请另做统计检验（如对样本级分数做 wilcox / limma，设计矩阵用 `group_id` + 协变量）。
