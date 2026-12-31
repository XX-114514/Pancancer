# Figure 4 解读

**主线。** A–B 展示 Atlas31 L4 v1.4 的精细细胞亚群如何在样本间共变，以及这些细胞组成如何随主导模块分组。C–E 在相同的分组框架下描述样本级 RNA 特征。图中较容易辨认的例子是 CM03 的干扰素相关特征、CM04 的缺氧和炎症相关特征，以及 CM09 的增殖相关特征。英文图注与图同目录。[英文图注](Figure_4_Atlas31_13CM_caption.md)

## A · 细胞亚群的共变结构

行和列对应同一组 133 个精细细胞亚群。颜色表示跨样本细胞比例的 Pearson 相关系数。亚群按最大 CoVarNet 载荷归入一个 CM，再在组内排序。沿对角线的暖色块显示部分同组亚群在样本间共同升降，离对角线的有色块则显示跨组的相关性。相关性和模块分组均来自同一套细胞比例。比例分母与测量覆盖差异可能影响相关结构。

## B · 1,084 个样本单元的组成

每列是一个样本单元，按主导 CM 分组并在组内按癌种排序。每行沿用 A 的顺序，颜色表示该亚群比例在 1,084 个样本单元中的标准化值。各主导模块组有 38–148 个样本单元。分组后可见局部的相对丰度升高，也可见同一组内的样本差异。主导 CM 本身由细胞组成推得，因此此面板描述原队列内的分层。图顶端的癌种注释可用于查看各分组的构成。

## C–E · 由样本级 RNA 推断的分子活动

C、D 和 E 分别显示 14 个 PROGENy 通路、41 个 CytoSig 细胞因子响应和 45 个由 297 个候选中筛选的 DoRothEA 转录因子。每个回归比较某 CM 主导的样本与其余样本，并调整癌种和研究来源。下表摘录图中可见的回归系数 β。正值表示该 OLS 对比中推断活性较高，数值以各活性分数为单位。

| 主导 CM | C · PROGENy | D · CytoSig | E · DoRothEA | 图中读法 |
| --- | --- | --- | --- | --- |
| CM03 | JAK–STAT +14.92 | IFNG +6.82，IFNL +5.81 | STAT2 +9.58，IRF1 +3.93 | 干扰素相关特征在三类 RNA 签名中方向一致。A 中也有多个带 IFIT1 或 CXCL10 注释的亚群。 |
| CM04 | Hypoxia +5.35，TGFβ +3.64 | TGFB1 +9.02，IL1B +8.16 | HIF1A +4.15，NFKB1 +4.10 | 缺氧、TGFβ 响应和炎症相关特征并存。A 中该组包含髓系、成纤维细胞和内皮亚群。 |
| CM09 | JAK–STAT +2.06 | IL2 +2.91 | E2F4 +4.17，E2F2 +2.57 | E2F 活性与 A 中多个 cycling 淋巴细胞亚群相呼应，可作为增殖相关线索。 |

颜色深浅请结合各面板的色标读取。例如 C 中 CM03 的 JAK–STAT 正向系数超过色标上限，表中保留原始系数。白点表示原图线性模型的 BH 校正 *P* 值分档。这里按项目 G-10 将 C–E 的系数用于描述性解读。跨来源置换和匹配基因集零分布结果属于后续证据。三套分数使用同一份伪批量 RNA 表达，细胞组成和细胞内状态都可能产生这些特征。

## 论文表述建议

> Sample units stratified by dominant covariation module showed distinct composition profiles and exploratory RNA-derived activity patterns. CM03 showed higher inferred interferon-related activity, whereas CM04 showed higher hypoxia- and TGFβ-related activity. The most prominent transcription factor contrasts for CM09 included E2F family members, consistent with the cycling lymphocyte subsets assigned to this module.

此图展示了全部 13 组。该版本上游模块门控中，CM01、CM05、CM09 和 CM10 通过全部四项。CM03 受覆盖度门控限制，CM04 受随机种子稳定性门控限制。写作中可将 CM03 和 CM04 作为探索图例，并把 CM09 的模块门控与下游活性对比的证据等级分别表述。

本页核对了 A 的节点表、B 的样本分组输入、C–E 的完整结果及 E 实际绘出的 45 个 TF。项目规则使用 `4741ec3c6a637d534ce566a2f3bcc214bba060b7`，涉及 annotation、gene-space、modules、stats、publishing 和 server 卡片。[绘图数据与来源](data/README.md) · [上游模块记录](https://github.com/XX-114514/Pancancer_log/blob/4741ec3c6a637d534ce566a2f3bcc214bba060b7/runs/20261223_atlas31_v14_cluster13.md)
