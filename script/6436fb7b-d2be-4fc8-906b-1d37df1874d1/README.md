> 工作流里使用时 `pb_rds` 由上游节点（聚合脚本）通过边自动传入，本节点只需填其余参数。
> `ref_group` / `case_group` 必须出现在伪 bulk 的 `group_id` 里，并决定 logFC 方向与对比系数
> `group_id<case_group>`。
> 注意：`analysis_name` 不在 io_schema 中，由系统自动注入到 params.json（产物文件名前缀）；
> 若为空，脚本自动用 `muscat_ds` 作为筛选前缀（产出 `muscat_ds_muscat_ds_all.tsv` 等），不影响结果内容。