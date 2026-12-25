# GSVA 模块分数 limma 差异分析与箱线图

读取上游「GSVA 模块打分（伪bulk，基因集×样本）」节点产出的分数长表，对每个 **基因集 × 细胞类型** 用
`limma` 做 case vs ref 的差异分析（可选按共享表型文件矫正 sex、age 等协变量），输出差异结果表与带
显著性标注的分面箱线图。

## 一、输入数据要求

| 输入 | 格式 | 要求 |
| --- | --- | --- |
| `gsva_scores`（GSVA 分数长表） | TSV，首行表头 | 必须含列 `geneset`、`cluster`、`sample`、`group`、`score`（即上游 GSVA 节点的 `gsva_scores` 产物） |
| `pheno_file`（表型文件，可选） | tsv / csv，首行表头 | 含样本 ID 列（如 `origid`）与要矫正的表型列（如 `sex`、`age`）。样本 ID 要与 `gsva_scores$sample` 一致。工作流里由共享输入节点 `input-pheno_file` 传入 |

示例（`gsva_scores` 前几行）：

```
geneset                       cluster    sample   group  score
response_to_type_I_interferon mDC        1468724  SCZ    0.2261
response_to_type_II_interferon mDC       1468724  SCZ    0.0731
```

示例（`pheno_file` 前几行）：

```
origid	sex	age
30_D_244	Male	32
30_D_190	Male	35
```

## 二、参数说明

| 参数（request_param 键） | 类型 | 必填 | 说明 |
| --- | --- | --- | --- |
| `gsva_scores` | 对象（FileSelect） | 是 | `{"file": "<GSVA 分数长表文件ID>"}`，脚本从 `params$gsva_scores$path` 读路径。工作流里由上游 GSVA 节点通过边自动传入 |
| `pheno_file` | 对象（FileSelect） | 否 | `{"file": "<表型文件ID>"}`；工作流里由共享输入节点 `input-pheno_file` 通过边自动传入，不需要在节点参数里写 |
| `pheno_cols` | 字符串 | 否 | 要矫正的表型列名，逗号分隔，如 `sex,age`；留空则设计矩阵只有 `group` |
| `pheno_id_col` | 字符串 | 否 | 表型文件中样本 ID 列名，留空取第一列 |
| `ref_group` | 字符串 | 否（默认 `HC`） | 对照组取值 |
| `case_group` | 字符串 | 否（默认 `SCZ`） | 实验组取值，`logFC > 0` 表示 case 分数高于 ref |
| `p_threshold` | 数字 | 否（默认 0.05） | 显著性判定用的 `p_adj` 阈值 |
| `lfc_threshold` | 数字 | 否（默认 0） | 显著性判定用的 `\|logFC\|` 下限 |
| `analysis_name` | 字符串 | 是 | 产物文件名前缀（系统自动注入），不可为空；文件名中的空格会被替换为 `_` |

### 参数示例（可直接复制运行）

```json
{
  "gsva_scores": { "file": "2136025572579479552" },
  "pheno_file": { "file": "2135988744455458816" },
  "pheno_cols": "sex,age",
  "pheno_id_col": "origid",
  "ref_group": "HC",
  "case_group": "SCZ",
  "p_threshold": 0.05,
  "lfc_threshold": 0,
  "analysis_name": "Mye2_origid_celltype_GSVA_limma"
}
```

> 关键提醒：`gsva_scores` / `pheno_file` 都是对象 `{"file": "<文件ID>"}`（文件 ID，不是路径）；
> 工作流里两者都由边自动传入，只需填其余字段。给出了 `pheno_cols` 却没给 `pheno_file` 会直接报错。

## 三、输出产物

| 产物 | 契约名 | 内容 |
| --- | --- | --- |
| `<analysis_name>_gsva_limma_diff.tsv` | `gsva_limma_diff` | 每个 基因集×细胞类型 一行：`geneset`、`cluster`、`n_ref`、`n_case`、`logFC`、`AveExpr`、`t`、`p_val`、`p_adj`、`significant` |
| `<analysis_name>_gsva_limma_boxplot.png` | `gsva_limma_boxplot_png` | 分面箱线图（行=基因集、列=细胞类型，`scales = "free_y"`），按组着色并叠加样本散点，每个分面标注 limma `p.adj`；坐标轴与标题的方法标签取自分数表的 `method` 列（`gsva` → GSVA，`ssgsea` → ssGSEA） |
| `outputs.json` | — | 上述产物的登记信息 |

## 四、运行方式

### 1. 在节点里按表单跑（推荐）

在项目里选本脚本建分析节点，按表单选 GSVA 分数表与表型文件、填协变量列与两组取值，然后运行。

### 2. 用脚本 ID 直接建节点（Agent 调用方式）

```
create_analysis_node_script(
  script_id: "<脚本 ID>",
  name: "Mye2 伪bulk GSVA 分数 limma 差异分析",
  request_param: <上面的参数示例>
)
run_analysis_node(analysis_node_id: "<上一步返回的 analysis_node_id>")
```

## 五、注意事项

- 模型：`limma::lmFit(score ~ group [+ 协变量])` + `eBayes()`，取 `group<case_group>` 系数；每个 基因集×细胞类型
  单独拟合（一行矩阵），`p_adj` 是 limma 的 `adj.P.Val`（BH）。
- 协变量从 `pheno_file` 按 `pheno_id_col` 与 `gsva_scores$sample` 匹配后 join；数值列按连续变量、字符列按
  factor 进入设计矩阵，缺失协变量的样本被剔除（日志打印矫正的列与匹配到的样本数）。
- 每组样本数 < 2 的 基因集×细胞类型 会被跳过（日志打印「跳过 … 样本不足」）。
- 箱线图标签只用 ASCII（`limma p.adj = …`），避免容器缺中文字体导致乱码。
- 依赖：`limma`、`ggplot2`、`dplyr`、`readr`、`jsonlite`（容器 `rocker-tidyverse-r-seurat` 已具备，limma 4.0.1）。
