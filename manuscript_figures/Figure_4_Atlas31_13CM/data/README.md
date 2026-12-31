# Figure 4 绘图数据与服务器位置

以下目录仅用于本私有仓库的图件归档。[逐文件服务器绝对路径、字节数及 SHA-256](server_sources.tsv)涵盖绘图输入和统计输出。

| 面板 | 归档内容 | 服务器原件 |
| --- | --- | --- |
| A、B | [`inputs/cluster/`](inputs/cluster/) 中的 133 节点细胞比例、样本癌种和研究来源、模块载荷、样本主导 CM 及门控表 | Atlas31 下游目录的 `cluster/` |
| C、D、E | [`inputs/activity/`](inputs/activity/) 中的 PROGENy、CytoSig、DoRothEA 样本级活性，回归分组与协变量来自同一份 `inputs/cluster/` | Figure 4 run 根目录下的三份 `*_activity.tsv` 及 Atlas31 下游目录的 `cluster/` |
| A、C、D、E | [`results/`](results/) 中的 A 面板亚群排序表、三个活性分析的完整回归表和活性计算摘要 | Figure 4 run 的 `tables/` 与 `activity_summary.json` |
| A–E | [`plot_values/`](plot_values/) 中的 A 面板相关矩阵、B 面板标准化丰度和列注释、C–E 面板系数及校正 *P* 值 | 由归档输入复现后导出。C–E 按实际绘图列序保存，并附各面板的色标截断值。 |

归档中的样本单元统一以 `S0001` 至 `S1084` 连接。细胞比例、模块标签、癌种、研究来源、活性分数和排列用于绘图的取值保留。样本元数据只保留 `unit`、`source`、`oncotree`，主导模块表只保留 `unit` 和 `CMT`。`W.tsv`、`gate.tsv`、结果表和摘要是逐字节副本。[字段与校验值](server_sources.tsv)

## 服务器目录

- Atlas31 下游目录为 `/data4/01.projects/USER002/01.xiongxin/atlas31_v14_downstream_20261222`。
- Figure 4 run 为 `/data4/01.projects/USER002/01.xiongxin/Pan-cancer/python/PanCancer/Project_v5/runs/20261231_atlas31_13cm_fig4_panels_v1`。原始单图位于其中的 `figures/`，绘图脚本为 `plot_fig4_panels.R`，活性计算脚本为 `compute_activities.py`。
- 如需重新计算活性，服务器输入还包括 Atlas31 下游目录的 `mofa_input/aggregate.npz`、`mofa_input/coldata.tsv` 和 `mofa_input/genes.tsv`。Figure 4 run 另存 PROGENy、CytoSig 和 DoRothEA 先验网络 `prior_*.tsv`。本归档从已算好的 `*_activity.tsv` 复现图件。
