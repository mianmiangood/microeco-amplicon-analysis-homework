# Microeco Amplicon Analysis：官方示例数据完整复现报告

**执行日期：** 2026-12-15（Asia/Shanghai）  
**分析对象：** 官方协议的 16S rRNA 基因扩增子示例数据，不是稻麦项目真实数据

## 摘要

本报告按 Liu 等发表于 *Nature Protocols* 的协议，使用官方 `microeco_protocol_v1` 仓库中的数据与代码完成扩增子经验分析流程：[A workflow for statistical analysis and visualization of microbiome omics data using the R microeco package](https://doi.org/10.1038/s41596-025-01239-4)。

实际运行版本为 R 4.6.2、microeco 2.5.0、file2meco 0.9.1，高于官方 README 规定的最低版本 R 4.4.0、microeco 2.4.0、file2meco 0.9.0。共生成 236 个经官方脚本命名的输出文件；自动核对覆盖的 137 个静态文件名全部存在，日志、对象维度与关键统计结果相互一致。

在这套玉米根际/土体/内生菌示例数据中，证据支持的主要结论是：

1. **微生境区室是最大的群落分化轴。** 土体、根际、内生菌 α 多样性依次下降，PCoA 与核心 ASV 交集也显示明显的区室结构。
2. **施肥是根际群落变异的主要处理因素，轮作主效应较弱。** 双因素 PERMANOVA 中施肥解释 30.97% 的根际 β 多样性变异，轮作解释 4.54%，交互解释 7.68%。
3. **施肥对多样性的影响主要集中在内生菌。** NPK 条件下内生菌 Shannon 多样性高于 NPKS，而土体和根际经多重校正后均不显著。
4. **不同施肥制度富集不同分类群。** CK 富集多种寡营养/慢生长相关分类群；NPK 富集 Burkholderiaceae、Pseudomonas、Serratia 等 γ-变形菌分类群；NPKS 富集 Massilia、Rhodanobacter、Stenotrophomonas 等。
5. **磷、硝态氮、pH、土壤有机质和含水量与根际群落结构显著相关。** PN 的 Mantel 与偏 Mantel 相关最强，但这是观察性关联，不能据此断言因果。
6. **施肥状态比轮作状态更容易由菌群预测。** 属水平随机森林区分施肥处理的独立测试准确率为 91.67%，区分轮作为 58.33%；用属水平预测 pH 的测试集 R² 为 0.5052。样本量仅 90，这些结果应视为示例性预测证据。

这些生物学结论只适用于官方示例数据，不能直接外推到用户未来的稻麦或任何其他试验。

## 1. 数据、软件与可复现性

### 1.1 示例数据

官方 README 说明，扩增子输入来自已发表研究 *Crop rotation and fertilization shape the microbiomes of maize rhizosphere soil with distinct mechanisms*（DOI: [10.1007/s11104-024-06847-9](https://doi.org/10.1007/s11104-024-06847-9)）。数据包含 90 个样本，设计为：

- 区室：Bulk soil、Rhizosphere、Endophyte，各 30 个样本；
- 种植制度：CC、RC，各 45 个；
- 施肥：CK、NPK、NPKS，各 30 个；
- 六种组合 CC-CK、CC-NPK、CC-NPKS、RC-CK、RC-NPK、RC-NPKS，各 15 个。

元数据还包含 pH、NO3、NH4、TN、PN、PC、SOM、AP、Resp、AK、EC、MN、MC 等环境变量以及配对植物 ID。

### 1.2 官方与本地版本

| 项目 | 官方要求或提交 | 本次实际使用 |
|---|---|---:|
| R | ≥ 4.4.0 | 4.6.2 |
| microeco | ≥ 2.4.0 | 2.5.0 |
| file2meco | ≥ 0.9.0 | 0.9.1 |
| 官方协议代码 | `ChiLiubio/microeco_protocol_v1` | `a24f82eec6e4812fdfe86281f32da4b506621008` |
| 官方教程 | `ChiLiubio/microeco_tutorial` | `2df9bbccb70694230d83fbfbb9447a466beee13d` |

官方输入文件的 MD5 和全部 R 包版本分别记录在 `results/summary/input_md5.csv`、`installed_packages.csv`、`environment_manifest.txt`。

### 1.3 执行范围

实际执行：

- Steps 2–15：全部经验扩增子分析；
- Steps 19–22：ASV/属水平分类、Boruta 筛选、随机森林、SVM 比较、pH 回归；
- `scripts/12b_recover_diff_remaining.R`：Step 12 的透明恢复执行。

未执行：

- Steps 16–18：模拟群落的方法学基准，不是对示例数据的经验推断；
- Steps 23–31：宏基因组 HUMAnN/Bracken、代谢组及跨组学分析，超出“扩增子”范围。

### 1.4 “完美复现”的证据边界

本地核验达到以下程度：

- 官方协议仓库与教程已固定提交并离线保存；
- 使用官方原始 QIIME2-QZA、元数据和同一脚本参数；
- 17 个官方脚本直接运行成功；
- 官方 Step 12 的唯一直接运行中断发生在 MaAsLin3 对 615 个 ASV 批量生成单特征 PNG 时，错误为 Windows PNG 设备不能处理过长路径。恢复脚本保留中断前的全部输出，只关闭 `plot_summary_plot` 与 `plot_associations` 两个可选绘图开关，不改变公式、数据、标准化、显著性阈值或返回表格，并继续完成剩余方法；
- 137/137 个可静态解析的官方输出文件名存在；归一化对象、分类/回归动态输出族均存在；
- 关键数值、维度、警告和图形与官方代码注释/教程语义一致。

不能声称“与论文图逐位或逐像素相同”，原因是官方代码仓库没有提供经验部分的数值金标准表或原图数值；复现实验与基准比较必须区分。可复核的结构性复现结果为 **通过**，见 `reports/reproduction_check.json`。

### 1.5 自建 SKILL 与调用记录

为使分析流程可被后续扩增子项目复用，本项目将文献溯源、阶段路由、统计护栏、已知警告与交付核验封装为自建 SKILL **`microeco-amplicon-analysis`**，并安装到个人 Codex 技能目录。SKILL 位于 `skills/microeco-amplicon-analysis/`：

- `SKILL.md`：适用边界、Audit 与新数据运行两种模式、统计与发布护栏；
- `references/workflow.md`：官方 Steps 2–15、19–22 与本项目脚本、输出和限制的映射；
- `scripts/verify_project.py`：只读检查关键路径、输出数量、HTML 自包含性和复现核验状态；
- `agents/openai.yaml`：技能显示名、简介与默认调用提示。

工作流按“文献与版本冻结 → 官方阶段执行/日志记录 → 结构化结果提取 → 自动复现核验 → HTML 报告渲染”设计。实际分析阶段由 `run_official_step.R`、恢复脚本及 15–20 系列提取/核验脚本执行并保存证据；项目收尾时显式调用已安装的 `microeco-amplicon-analysis` SKILL 审计模式完成最终检查：16 类关键路径通过，236 个官方输出文件存在，137/137 静态预期文件匹配，4 张报告图片全部内嵌，11 个表格被正确包装，12 个目录链接无断链，官方复现核验退出码为 0。SKILL 将结果核验定位为结构、统计与证据一致性检查，不把它夸大为缺少金标准时的逐位数值等同。

## 2. 预处理与归一化

### 2.1 导入与质量控制

官方 Step 2 通过 `qiime2meco()` 读取 feature table、taxonomy、rooted tree 和 representative fasta，并与样本表匹配。

| 对象 | 样本数 | 非零 ASV | 样本测序深度范围 |
|---|---:|---:|---:|
| 导入并整理后的 `amplicon_16S_microtable_raw` | 90 | 33,079 | 26,801–193,927 |
| 去除非古菌/细菌、线粒体、叶绿体并整理后的 `amplicon_16S_microtable` | 90 | 33,018 | 26,801–193,925 |
| 按 20,000 reads 稀释后的 `amplicon_16S_microtable_rarefy` | 90 | 22,777 | 全部为 20,000 |

清理后的分类界：古菌 246 个 ASV，细菌 32,772 个 ASV。所有样本深度均超过 20,000，因此 20,000 稀释未丢失样本；稀释后 10,241 个仅在原深度出现的低丰度/稀有 ASV 不再出现，这是官方日志明确给出的变化。

### 2.2 多归一化策略

官方 Step 4 为不同下游问题保留了不同数据尺度，而不是认定一种归一化“万能”：

- 稀释：20,000 reads，用于核心类群和部分 β 多样性；
- CLR、rCLR：用于组成型数据与机器学习输入；
- GMPR、CSS、TMM、RLE、TSS、DESeq2、Wrench：用于不同差异丰度或探索场景。

除稀释矩阵为 90 × 22,777 外，其余归一化对象均保持 90 × 33,018 的维度；CLR 范围为 −0.351 至 11.511，rCLR 为 −4.497 至 4.008，TSS 最大值约 0.752，符合各自变换尺度。完整范围表见 `results/summary/normalization_summary.csv`。

DESeq2 官方运行给出两项重要诊断：1,390 行具有较大 Cook 距离警告，且 31,158 个探针出现部分 NA 系数。这反映数据稀疏、零值多，不能把 DESeq2 输出当成无不确定性的金标准；后续结论因此同时参考多种方法，而不是只依赖 DESeq2。

GMPR 原 CRAN 包在 R 4.6 暂无 Windows 二进制包，本项目按 `lichen-lab/GMPR` 的公开算法实现了纯 R 兼容重建，并保持 microeco 的调用接口和输出语义。该实现是本环境中唯一非原编译二进制的统计组件，已在项目中明确披露。

## 3. 核心微生物组

官方 Step 5 在稀释数据中按“组内出现频率 ≥ 50% 且平均相对丰度 ≥ 0.05%”定义各微生境核心 ASV：

| 集合 | 核心 ASV 数 |
|---|---:|
| Bulk soil（S） | 437 |
| Rhizosphere（RS） | 386 |
| Endophyte（R） | 126 |
| 三者并集 | 574 |

交集结构：

| 交集 | ASV 数 | 占核心并集比例 |
|---|---:|---:|
| Bulk soil ∩ Rhizosphere ∩ Endophyte | 393 | 68.5% |
| 仅 Bulk soil ∩ Rhizosphere | 166 | 28.9% |
| 仅 Rhizosphere ∩ Endophyte | 12 | 2.1% |
| 仅 Endophyte | 2 | 0.3% |
| 仅 Bulk soil ∩ Endophyte | 1 | 0.2% |

**解释：** 绝大多数核心 ASV 被三类微生境共享；但该结果是在不同过滤深度和阈值下得到，不能单独解释为区室间“无差异”。它与 α/β 多样性共同说明：大量分类单元广泛存在，但相对丰度结构发生明显分化。

![核心 ASV 交集](<../results/official_run/Output/1.Amplicon/Stage3_coremicrobiome/Coretaxa_intersection.png>)

## 4. α 多样性及环境关联

### 4.1 区室梯度

按 20,000 reads 稀释数据计算，Shannon 指数均值 ± SD：

| 区室 | n | Shannon | Pielou 均匀度 |
|---|---:|---:|---:|
| Bulk soil | 30 | 7.048 ± 0.107 | 0.906 ± 0.005 |
| Rhizosphere | 30 | 6.292 ± 0.428 | 0.848 ± 0.047 |
| Endophyte | 30 | 2.977 ± 0.875 | 0.489 ± 0.125 |

从土体到根际再到内生菌，多样性和均匀度逐级下降；这为植物宿主/微生境选择提供了多样性层面的证据。

### 4.2 处理效应

- **轮作 Cropping：** 在三个区室内分别比较时，Bulk soil、Rhizosphere、Endophyte 的 Shannon 差异经 FDR 后均未通过 α = 0.05（校正 P 分别为 0.0885、0.5125、0.5125）。
- **施肥 Fertilization：** Bulk soil 和 Rhizosphere 的校正比较均不显著；Endophyte 显著。
- 内生菌 Shannon：CK 2.884 ± 0.722，NPK 3.847 ± 0.500，NPKS 2.201 ± 0.423。Wilcoxon 两两比较中，NPK > CK 的 FDR 校正 P = 0.01296，NPK > NPKS 的校正 P = 9.74 × 10⁻⁵；CK 与 NPKS 的校正 P = 0.0638。
- 内生菌双因素 ANOVA：Fertilization P = 7.03 × 10⁻⁷，Cropping × Fertilization P = 0.0314，Cropping 主效应 P = 0.1886。
- 跨区室线性混合模型将区室作为随机截距时，Fertilization 对 Shannon（P = 0.00642）和 Pielou（P = 0.000981）仍显著，但应理解为主要由区室间差异驱动的总体检验；分区室结果更适合定位效应来源。

**解释：** 与轮作相比，施肥对多样性的影响更强且具有区室特异性，尤其改变内生菌群落多样性。NPK 与 NPKS 方向不同，说明不能把“施肥”简单视为一个同质处理。

## 5. β 多样性、群落分异与环境驱动

### 5.1 群落排序和置换检验

根际稀释数据的 Bray–Curtis PCoA 前两轴解释率约为 26.4% 和 11.7%。CK 样本在 PCo1 上与 NPK/NPKS 明显分开；CC 与 RC 在各自施肥条件下有重叠。

![根际 Bray-Curtis PCoA](../results/official_run/Output/1.Amplicon/Stage5_BetaDiversity/BetaDiv_Rhizo_rarefy_PCoA_Bray.png)

PERMANOVA：

| 模型 | 项 | Df | R² | F | P |
|---|---|---:|---:|---:|---:|
| 六组单因素 | Group | 5 | 0.43196 | 3.6501 | 0.001 |
| 双因素 | Cropping | 1 | 0.04539 | 1.9180 | 0.037 |
| 双因素 | Fertilization | 2 | 0.30974 | 6.5434 | 0.001 |
| 双因素 | Cropping × Fertilization | 2 | 0.07682 | 1.6229 | 0.040 |
| 双因素 | Residual | 24 | 0.56804 | — | — |

在 CC 和 RC 内分别比较三种施肥时，三组两两对比全部显著：CC 内校正 P 为 0.009；RC 内校正 P 为 0.012、0.034、0.012。效应量 R² 约为 15.2%–41.4%。

- ANOSIM 六组整体 R = 0.7136，P = 0.001，方向与 PERMANOVA 一致。
- PERMDISP 检查组内离散度：F = 0.5543，P = 0.738，未发现离散度不等。因此 PERMANOVA 的显著组间差异不能简单归因于组内方差不同。

**解释：** 双因素模型中施肥解释约 31% 的变异，是轮作主效应（约 4.5%）的近七倍；轮作仍有统计信号，但相对于施肥较弱，且与之存在交互。统计显著不等于效应大：轮作主效应虽 P = 0.037，其 R² 仍有限。

### 5.2 环境因子关联

- dbRDA 全环境模型 R² = 0.6347，调整 R² = 0.3378；前三个约束轴均显著（dbRDA1 P = 0.001、axis2 P = 0.003、axis3 P = 0.008）。
- 联合模型顺序项检验中，pH（P = 0.002）、NO3（P = 0.001）、TN（P = 0.037）、PN（P = 0.001）显著；其余项在该联合顺序模型中没有独立显著贡献。
- 单变量 envfit 的 R² 较高者包括 PN = 0.819、AP = 0.645、MC = 0.569、SOM = 0.517、Resp = 0.474、TN = 0.441、NO3 = 0.382。
- Bray–Curtis Mantel：PN r = 0.586（FDR P = 0.0026）、AP r = 0.430（0.0026）、MC r = 0.351（0.0026）、NO3 r = 0.284（0.0026）、TN r = 0.229（0.0026）、SOM r = 0.204（0.0152）、pH r = 0.148（0.0371）。
- 偏 Mantel 后，PN r = 0.545、MC r = 0.331、AP r = 0.310、NO3 r = 0.238 仍显著（校正 P 均为 0.00433）。

**解释：** 养分（尤其 PN、有效磷、硝态氮）、pH 和土壤有机质/水分梯度共同描述根际群落差异。PN 在单变量和多变量调整后都最突出。由于这些环境变量并非随机操纵且彼此相关，结果应表述为“相关/解释”，不能写成“PN 导致群落变化”。

## 6. 差异丰度与生物标志物

### 6.1 ASV 水平：单一方法不稳定，跨方法共识更可靠

官方根际差异分析先保留相对丰度阈值 0.0001 以上、并去除未明确到属或含数字的属名后，共 615 个 ASV 进入施肥三组检验。不同方法得到显著 ASV 数差异很大：

| 方法 | 显著 ASV 数 |
|---|---:|
| GMPR + Wilcoxon | 408 |
| Wrench + Wilcoxon | 390 |
| LINDA | 347 |
| ALDEx2 Kruskal–Wallis | 311 |
| DESeq2 | 294 |
| MaAsLin3 | 268 |
| edgeR | 262 |
| metagenomeSeq | 241 |
| ALDEx2 t 检验 | 195 |
| ANCOM-BC2 | 78 |

所有 10 种方法均判为显著的交集为 **51 个 ASV**，占至少一种方法检出的 482 个 ASV 的 10.6%。其中包含 4 个 Burkholderia-Caballeronia-Paraburkholderia ASV、4 个 Nitrososphaeraceae ASV、4 个 Rhodanobacter ASV，以及 Granulicella、Massilia、Chujaibacter、Gemmatimonas、Terrimonas、Vicinamibacteraceae 等分类群。

**解释：** 方法选择会显著改变“显著特征列表”；最严格稳健的候选应由跨方法共识产生。ANCOM-BC2 较保守，GMPR/Wrench + Wilcoxon 较宽松。单看某一种方法并据此宣称唯一标志物证据不足。

### 6.2 属水平 LEfSe：三种施肥制度的不同富集谱

官方属水平 LEfSe 在 99 个可解释属中检出 71 个差异属：CK 33 个、NPK 17 个、NPKS 21 个。每组 LDA 最高的代表性属：

| 富集组 | 代表性属及 LDA 分数 |
|---|---|
| CK | Nitrososphaeraceae 3.91、RB41 3.86、Subgroup_7 3.58、Rokubacteriales 3.54、Vicinamibacteraceae 3.53、Roseisolibacter 3.42、Gaiella 3.40 |
| NPK | Burkholderia-Caballeronia-Paraburkholderia 4.29、Pseudomonas 3.82、Serratia 3.60、Acinetobacter 3.56、Herbaspirillum 3.48、Novosphingobium 3.36 |
| NPKS | Massilia 4.03、Rhodanobacter 3.86、Stenotrophomonas 3.55、Dokdonella 3.38、Granulicella 3.36、Chujaibacter 3.13、Arenimonas 3.12 |

多分类层级 LEfSe 检出 149 个差异分类单元：NPK 组以 Proteobacteria/Gammaproteobacteria/Burkholderiales/Burkholderiaceae 的高 LDA 为特征；NPKS 组以 Xanthomonadales/Rhodanobacteraceae/Oxalobacteraceae/Massilia 为特征；CK 组富集 Chitinophagales/Chitinophagaceae、Vicinamibacteria、Thermoleophilia、Blastocatellia 等。这些是分类学富集模式，不应脱离功能实验直接断言具体代谢功能。

![属水平 LEfSe](../results/official_run/Output/1.Amplicon/Stage6_Diff_abund/Diff_abund_test_Genus_singlefactor_lefse_LDAbar.png)

### 6.3 属水平 Beta 回归及环境相关

官方 Step 15 对相对丰度 >0.002 的属拟合并筛选出 39 个至少一个系数显著的属。与 LEfSe 一致的例子包括：

- Dokdonella 在 NPKS 相对 CK 的系数 +1.197（P = 9.15 × 10⁻²⁸）；
- Rhodanobacter 在 NPKS 相对 CK 的系数 +1.111（P = 2.93 × 10⁻¹⁵）；
- Herbaspirillum 在 NPK 相对 CK 的系数 +1.595（P = 4.13 × 10⁻¹⁰）；
- Novosphingobium 在 NPK 相对 CK 的系数 +0.742（P = 5.10 × 10⁻¹²）；
- Rokubacteriales、Nitrososphaeraceae、Roseisolibacter、Vicinamibacteraceae 等在 NPK/NPKS 相对 CK 为负系数；
- 这些模型的优势在于同时放入 Cropping 与 Fertilization，结果与单因素 LEfSe 的方向相互印证。

后续与 13 个环境变量的相关中，507 个属–环境检验有 102 个达到校正显著。最强的关联包括：Rokubacteriales 与 PN 负相关（r = −0.806，FDR = 3.85 × 10⁻⁵）、Armatimonadales 与 PN 正相关（r = 0.780）、Latescibacterota 与 PN 负相关（r = −0.779）、Dokdonella 与 SOM 正相关（r = 0.753）及与 Resp 正相关（r = 0.744）。这些结果进一步把施肥富集类群与养分梯度联系起来，但仍是相关性证据。

## 7. 机器学习：预测能力与边界

### 7.1 分类

| 任务 | 输入/筛选 | 训练/测试 | 测试准确率 | Kappa | 95% CI | 相对无信息率的 P |
|---|---|---:|---:|---:|---:|---:|
| ASV 分类轮作 | CLR，135 个特征 | 66/24 | 70.83% | 0.417 | 48.91%–87.38% | 0.032 |
| 属分类轮作 | 831 属中 Boruta 选 5 个 | 66/24 | 58.33% | 0.167 | 36.64%–77.89% | 0.271 |
| 属分类施肥 | 831 属中 Boruta 选 75 个 | 66/24 | 91.67% | 0.875 | 73.00%–98.97% | < 0.001 |

施肥三分类的测试集每个处理 8 个样本；混淆矩阵显示 CK 与 NPKS 各 8/8 正确，NPK 为 7/8 正确。属水平分类施肥的 Boruta 入选特征包括 Nitrososphaeraceae、Granulicella、RB41、Multiple Acidobacteriota subgroups、Streptomyces、Rhodanobacter、Massilia、Burkholderia 等，与差异丰度结果形成交叉证据。

![施肥属水平随机森林混淆矩阵](../results/official_run/Output/1.Amplicon/Stage7_Machine_learning/Classification_Genus_Fertilization_model_rf_confusionMatrix.png)

轮作分类的结果必须谨慎：ASV 模型的准确率点估计较高，但 95% CI 很宽且仅 24 个独立测试样本；经 Boruta 降至 5 属后，属模型不能优于 50% 无信息率。结合 PERMANOVA 的小效应量，证据应表述为“轮作存在较弱信号，但用 90 个样本建立稳定预测器证据不足”。

### 7.2 分类模型比较

Step 21 对全部样本的重复重采样中：

| 模型 | ROC AUC 均值 ± SD | 敏感度均值 ± SD | 特异度均值 ± SD |
|---|---:|---:|---:|
| 随机森林 RF | 0.760 ± 0.169 | 0.756 ± 0.145 | 0.667 ± 0.261 |
| 径向基 SVM | 0.569 ± 0.139 | 0.644 ± 0.308 | 0.444 ± 0.342 |

随机森林在本示例的轮作分类中平均表现更好，但折间波动大；SVM 有部分重采样达到迭代上限警告，不能把单次模型排序当成普适结论。

### 7.3 pH 回归

831 个属的相对丰度预测 pH：独立测试 n = 24，RMSE = 0.1512、R² = 0.5052、MAE = 0.1372。模型捕捉了中等强度的 pH–群落关系，但约一半测试方差仍未解释，不能用于诊断或因果推断。后续 RF 与线性模型的重采样比较中，普通 LM 多次出现秩亏拟合警告，说明高度稀疏且共线的属丰度不适合直接作为普通最小二乘的稳定预测矩阵。

## 8. 证据强度与适用边界

| 结论 | 证据强度 | 主要依据与限制 |
|---|---|---|
| 土体、根际、内生菌群落显著不同 | 强 | 90 样本设计、α 梯度、PERMANOVA、ANOSIM、核心交集一致；仍属观察性示例。 |
| NPK 与 NPKS 塑造不同根际群落 | 强 | PERMANOVA R² ≈ 31%、组内两两显著、PERMDISP 不显著、LEfSe/Beta 回归方向一致。 |
| 施肥对多样性影响主要在内生菌 | 中–强 | 内生菌 ANOVA/两两检验显著，土体/根际不显著；每组/区室样本有限。 |
| 轮作对群落有弱效应 | 中 | PERMANOVA R² ≈ 4.5%，P = 0.037；ASV ML 准确率有信号，但属 ML 不稳定，CI 宽。 |
| PN 等环境因子与群落相关 | 中–强 | Mantel、偏 Mantel、dbRDA 一致；环境变量相关且非随机干预，不能推断因果。 |
| 特定属可作为生物标志物 | 中 | 跨方法共识和独立模型重要性相互支持，但 LEfSe/差异检验依赖归一化与过滤；需独立数据验证。 |
| 菌群可预测施肥状态 | 中 | 测试准确率 91.67%，但单次 24 样本测试，CI 73%–98.97%；需要外部验证。 |

## 9. 官方文档对照与已发现的复现问题

### 9.1 自动核对结果

`scripts/19_verify_official_reproduction.py` 对官方脚本解析和本地结果检查的结果：

- 直接成功的官方步骤：2–11、13–15、19–22；
- Step 12：官方直接运行在 MaAsLin3 Fertilization 内部 PNG 生成时失败，恢复脚本完成；恢复不改变统计模型；
- 静态预期文件：137/137 存在；
- 总输出文件：236；
- 动态输出族：归一化 RData 12 个；ASV 分类 17 个；属 Cropping 18 个；属 Fertilization 18 个；pH 回归 6 个；
- 官方 README 最低版本要求全部满足。

完整机器可读结果见 `reports/reproduction_check.json`。

### 9.2 公开代码中的问题与处理

1. **Step 12 MaAsLin3 长路径绘图失败。** Windows 对 615 个 ASV 的逐特征 PNG 保存路径触发设备错误；关闭可选逐特征图后模型正常完成，表格和 RData 保留。该问题不影响显著性计算。
2. **Step 10 的 Aitchison NMDS 分数文件疑似写错对象。** 官方脚本在 `t2` 上完成 Aitchison NMDS 后，却写出 `t1$res_ordination$scores`，而 `t1` 是 Bray–Curtis 结果。对应 Aitchison *图*使用的是正确的 `t2`；本项目不把该分数 CSV 用于数值结论，并保留原样以记录复现事实。
3. **Step 14 的混合 Beta 回归出现 50+ 条警告。** 因而生物标志物结论主要依据无此警告的属水平 LEfSe、单因素/多因素 Beta 回归和 ASV 多方法共识；混合模型 CSV 仍保存供审计。
4. **Step 21 的 SVM 有迭代上限警告。** 其数值只作模型比较的示例，不作最优分类器的强结论。
5. **Step 22 的 LM 多次秩亏。** 随机森林测试指标可报告，LM 重采样结果不宜作为核心证据。
6. **DESeq2 归一化/差异阶段存在离群与 NA 警告。** 与稀疏组成型数据相符，因此采用多方法交叉。
7. **GMPR 的纯 R 兼容实现。** 因 R 4.6 无官方 Windows 二进制包，按官方算法重建；不声称其二进制与已归档 Rcpp 包相同。

### 9.3 为什么不能声称“逐位完美一致”

Nature Protocols 论文正文提供方法叙述，公开代码仓库提供可执行脚本和输入，但没有提供经验数据部分完整的基准数值结果包。因此，严谨的复现结论应分为：

- **可执行与结构复现：** 100% 完成，且有日志、文件清单、哈希和版本证据；
- **统计与生物学复现：** 关键量级、方向、显著性和图形结构一致，且发现了官方脚本自身的兼容/编码问题；
- **与论文原图逐像素相同：** 无法由公开仓库单独证明，不应宣称。

## 10. 对用户后续真实项目的使用建议

真实 ASV/OTU 数据到位后，应沿用同一流程，但重新执行所有数据特定判断，不能复用本报告的 P 值或标志物：

1. 用 `file2meco` 导入 QIIME2/QZA 或转换为 `microtable`，核对样本名、树、代表序列和元数据。
2. 根据真实实验目标过滤叶绿体/线粒体并检查测序深度；稀释阈值由最小深度和覆盖度决定，不机械照搬 20,000。
3. 同时保留组成型和计数归一化：α/β 排序与差异丰度所用数据不应混为一谈。
4. 对处理效应预先定义对比；β 多样性报告 R²、置换 P、离散度检验和多重比较校正。
5. 差异丰度至少用两种机制不同的方法，并报告跨方法交集；不要只展示 P 值最小的单方法结果。
6. 若用于预测，按独立样本、配对结构或时间/田块分组切分训练测试集，避免同一植物或同一小区样本泄漏到两侧。
7. 将原始数据、版本、脚本、日志和输出按本项目相同的目录结构归档。

## 11. 关键文件索引

- `results/official_run/Output/1.Amplicon/Stage2_amplicon_microtable`：原始、清理和 10 种归一化对象；
- `Stage3_coremicrobiome`：核心 ASV、交集数据和图；
- `Stage4_AlphaDiversity`：稀释曲线、α 指标及各种检验；
- `Stage5_BetaDiversity`：距离矩阵、PCoA/NMDS/PCA/DCA、PERMANOVA/ANOSIM、dbRDA/RDA/CCA、Mantel；
- `Stage6_Diff_abund`：ASV 多方法差异、LEfSe、Beta 回归、环境相关及图；
- `Stage7_Machine_learning`：ASV/属分类、Boruta、RF 重要性、ROC/PR、多模型比较、pH 回归；
- `results/summary`：本项目生成的机器可读摘要；
- `reports/official_run`：逐步完整日志；
- `scripts`：环境安装、运行、恢复、结果提取和官方核验脚本。
