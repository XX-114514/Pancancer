# Figure 4 · Atlas31 L4 v1.4 的 13 个共变模块

- [Figure 4（含英文图注 PDF）](Figure_4_Atlas31_13CM_with_caption.pdf)
- [英文图注（Markdown）](Figure_4_Atlas31_13CM_caption.md)
- [逐面板中文解读](Figure_4_Atlas31_13CM_interpretation.md)
- [A–E 原始单图（PDF 和 PNG）](panels/)
- [单图绘图与组图代码](code/)
- [绘图输入、结果与服务器位置](data/README.md)

## 复现绘图

从本目录运行。R 端依赖 ComplexHeatmap、circlize 和 RColorBrewer。Python 端依赖 PyMuPDF 和 Pillow。

```sh
Rscript code/plot_fig4_panels.R data/inputs reproduced_r
python code/assemble_fig4.py --panels panels --output reproduced_figure
```

R 命令逐张生成 A–E 的 PDF 和 PNG，并保存统计表与作图矩阵。追加第三个参数可以只输出指定面板，例如 `Rscript code/plot_fig4_panels.R data/inputs reproduced_e E`。用新渲染的面板组图时，把 Python 命令的 `--panels` 改为 `reproduced_r/figures`。组图命令同时生成单页组图、600 dpi PNG 和图注附在下方的 PDF。`code/original/` 保存服务器原始分析脚本。

已用归档输入重绘 A–E。五张 PNG 与服务器原图逐像素一致，四份统计表的行键和数值均通过核对。A、B 的作图矩阵经独立计算复核，C–E 的列顺序与原始 PDF 一致。重绘后组装得到的 600 dpi PNG 与归档组图的 SHA-256 一致。
