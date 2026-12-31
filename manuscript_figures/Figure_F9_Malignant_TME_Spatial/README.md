# Figure · F9 恶性–TME 耦合因子与三癌种 Xenium 5K 空间验证

- [主图（矢量 PDF）](Figure_F9_Malignant_TME_Spatial.pdf)
- [主图（600 dpi PNG）](Figure_F9_Malignant_TME_Spatial.png)
- [主图 + 英文图注（PDF）](Figure_F9_Malignant_TME_Spatial_with_caption.pdf)
- [英文图注（Markdown）](Figure_F9_Malignant_TME_Spatial_caption.md)
- [逐面板中文解读与证据边界](Figure_F9_Malignant_TME_Spatial_interpretation.md)
- [A–F 独立单图（PDF 与 400 dpi PNG）](panels/)
- [脱敏绘图数据](data/)
- [数据导出与绘图脚本](code/)

## 数据来源（只读导出并脱敏）

1. `20261208_integration_v2_MOFAcell_malignant_view_v1`（[run 报告](https://github.com/XX-114514/Pancancer_log/blob/main/runs/20261208_integration_v2_MOFAcell_malignant_view_v1.md)）
2. `20261209_F9_spatial_TNBC_v1`（[run 报告](https://github.com/XX-114514/Pancancer_log/blob/main/runs/20261209_F9_spatial_TNBC_v1.md)）
3. `20261209_F9_spatial_replication_RCC_MEL_v1`（[run 报告](https://github.com/XX-114514/Pancancer_log/blob/main/runs/20261209_F9_spatial_replication_RCC_MEL_v1.md)）

所有患者/切片标识符在本地 `data/` 中均已匿名化为 `TNBC_P01–P44`、`RCC_P01–P10`（`RCC_S01–S42`）及 `MEL_S01–S15`。

## 复现绘图

从本目录运行（依赖 Python 3 + `matplotlib`、`numpy`、`pandas`）：

```sh
python code/plot_figure_f9.py
```

如需从服务器重新导出脱敏输入与 Xenium 血管距离分档曲线（只读，BLAS 单线程保护）：

```sh
python code/export_f9_figure_data.py --host <ssh_alias> --runs-root <runs_dir> --data-exp-root <processed_dir> --remote-python <python_path>
```
