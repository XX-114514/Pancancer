# Atlas31 L4 v1.4 · CoVarNet 模块网络

[带英文图注的 PDF](Atlas31_four_modules_with_caption.pdf) · [矢量 PDF](Atlas31_four_modules.pdf) · [中文逐模块解读](Atlas31_four_modules_interpretation.md) · [英文图注](Atlas31_four_modules_caption.md)

![四个通过门槛的模块与完整节点名](Atlas31_four_modules.png)

| 面板 | 组成命名 | 原图边数 | r > 0.5 保留边数 |
|---|---|---:|---:|
| [a · CM01](panels/Panel_a_CM01.pdf) | 记忆样 T 细胞与 FOXP3 Treg | 27 | 2 |
| [b · CM05](panels/Panel_b_CM05.pdf) | 多谱系应激与即时早期反应 | 50 | 4 |
| [c · CM09](panels/Panel_c_CM09.pdf) | 增殖与耗竭样 T 细胞伴 TNFRSF9 Treg | 41 | 2 |
| [d · CM10](panels/Panel_d_CM10.pdf) | CD16 NK、单核细胞与 TEMRA 样 CD8 T | 40 | 3 |

## 其余图件

原始 13 模块图涵盖 1,084 个样本单元、133 个亚群、34 个癌种代码。各图提供 PDF 和 300 dpi PNG。[图件目录](figures/) · [单独面板](panels/) · [简码表](data/plot_values/Node_label_key.tsv)

- [论文式图集合订本](figures/Atlas31_CoVarNet_Paper_Figures.pdf) 收录 [Fig. 2 式网络总览](figures/Main_Fig2_Atlas31_CoVarNet.pdf)、[扩展图 3 式 NMF 诊断](figures/Extended_Data_Fig3_Atlas31_NMF.pdf)、[扩展图 11–12 式泛癌分布](figures/Extended_Data_Fig11_12_Atlas31_PanCancer.pdf) 和 [阈值敏感性](figures/Sensitivity_r05_Atlas31.pdf)。
- 教程对应图包括 [秩扫描](figures/Tutorial_01_rank_survey.pdf)、[完整载荷](figures/Tutorial_02_weight_all.pdf)、[前 15 位载荷](figures/Tutorial_03_weight_top.pdf)、[样本活性](figures/Tutorial_04_distribution.pdf)、[逐模块网络](figures/Tutorial_05_network_each.pdf) 和 [全局网络](figures/Tutorial_06_network_global.pdf)。
- [四模块原始全名版](figures/Atlas31_four_modules_full_names.pdf) 保留命名前的面板。上述图件使用同一套拟合。

## 重绘

Python 依赖 NumPy、pandas、SciPy、Matplotlib、NetworkX 和 PyMuPDF。以下命令从本目录运行。首条重绘 13 模块图和教程图，第二条重绘四模块原版，第三条生成命名版、单面板、图注版和载荷表。

```sh
python code/plot_covarnet.py --output reproduced
python code/plot_four_modules.py
python code/named_modules.py
```

[数据说明](data/README.md) · [绘图脚本](code/) · [作者代码](https://github.com/QiangShiPKU/CoVarNet/tree/e59b3149)
