# Figure F9 脱敏绘图数据说明

本目录仅保存重绘 `Figure_F9_Malignant_TME_Spatial` 所需的汇总结果表、脱敏分析单元指标与代表性切片 100 µm 相对坐标网格，不含原始患者编号、原始表达矩阵或凭据。

| 子目录 | 对应面板 | 内容说明 | 上游运行 |
| --- | --- | --- | --- |
| `mofa/` | A, B, C | 6 视图 × 10 因子 $R^2$、预登记门控表、F9 各视图前 15 正/负极数值载荷、Gavish 2023 恶性元程序关联、应激与共享基因剥离表、CNV 分档耦合表及跨设定/CNV-strict 重拟合匹配表 | `20261208_integration_v2_MOFAcell_malignant_view_v1` |
| `spatial/` | E, F | TNBC（GSE348499）、RCC（S-BIAD4387）、MEL（GSE316387）三癌种 Xenium 5K 主分析与敏感性汇总 JSON 及脱敏单元级表 | `20261209_F9_spatial_TNBC_v1`、`20261209_F9_spatial_replication_RCC_MEL_v1` |
| `spatial_curves/` | D, F | 三癌种 5 档离最近血管距离（`0–25` 至 `>200 µm`）恶性缺氧与匹配零分布轨迹（`sp2_distance_bin_curves.tsv`），以及脱敏示例 TNBC 切片 `TNBC_P04` 的相对坐标 100 µm 网格（`tnbc_example_100um_bins.tsv`）与内皮分布 | 同上，由 `code/export_f9_figure_data.py` 只读提取 |

所有患者与切片键均在导出阶段匿名化为 `TNBC_P01–P44`、`RCC_P01–P10`（`RCC_S01–S42`）及 `MEL_S01–S15`，示例切片坐标已平移至局部相对原点 `(0, 0)`。
