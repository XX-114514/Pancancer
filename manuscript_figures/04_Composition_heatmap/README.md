# 04 · 泛癌细胞组成热图（Atlas 与 ICI）

| 图 | 内容 | 癌种 | 患者 |
|---|---|---:|---:|
| [04A](figures/04A_Atlas_cell_state_enrichment.pdf) / [04C](figures/04C_Atlas_cell_state_proportion.pdf) | Atlas 相对富集 / 绝对比例 | 30 | 714 |
| [04B](figures/04B_ICI_cell_state_enrichment.pdf) / [04D](figures/04D_ICI_cell_state_proportion.pdf) | ICI 治疗前相对富集 / 绝对比例 | 3 | 111 |
| [04B_wide](figures/04B_ICI_cell_state_enrichment_wide.pdf) / [04D_wide](figures/04D_ICI_cell_state_proportion_wide.pdf) | ICI 扩展版，加入谱系富集队列，建议作补充图 | 7 | 208 |

每张图有 PDF、SVG 和 600 dpi PNG。另见[英文图注](04_Composition_heatmap_caption.md)、[主版本规则](code/RULES.md)和[扩展版规则](code/RULES_WIDE.md)。

## 复现绘图

R 端依赖 ComplexHeatmap、circlize 和 svglite，字体为 Liberation Sans。从本目录运行，新图写入 `data/`：

```sh
Rscript code/plot.R atlas data
Rscript code/plot.R ici data
(cd code && Rscript plot_wide.R ../data/ici_wide)
```

`compute.py` 和 `compute_wide.py` 从细胞级注释表重新计算矩阵，只能在存有原始数据的服务器上运行。`compute_wide.py` 还需要主版本的私有输出和 `gse123813_histology.sh` 生成的表。

## 数据

- `data/atlas`、`data/ici`：`major_*` 和 `identity_*` 是图中数值，`state_*` 和 `cluster_*` 是未绘制的另外两种视图，三种视图不可相加。富集值未截断。
- `data/ici_wide`：扩展版矩阵，另有各来源对比 `dataset_proportion.tsv` 和取样方式汇总 `capture_summary.tsv`。
- 其余为患者数、纳入情况、谱系覆盖率、行列顺序和敏感性分析。
- `NA` 表示数据不足，`0` 表示真实为零。
- 患者级和样本级表含原始患者编号，未上传。

## 解读限制

- 主版 ICI 只有 COADREAD、BRCA、HNSC 有足够的治疗前全组织样本，富集值只在这三个癌种之间比较。
- Atlas 只用原发部位样本，全部为转移灶的 MEL 因此不在图中。30 个癌种中有 16 个只来自一个数据集，癌种差异与数据集差异无法区分。
- GSE305078（BRCA）同时在两个队列中，两边的 BRCA 不独立。
- GSE246613（BRCA）按免疫和非免疫组分分别处理后合并，解读 BRCA 主要谱系时需注明。
- 扩展版的 T 与 NK 分母分开计算，不能与主版逐值比较。
- 带 “-like” 的名称描述表达程序，不代表已验证的单细胞身份。
