# ProtVis 蛋白组分析分步操作指南

## 1. 安装和启动

在新的 R 会话中安装 ProtVis 和配套数据包。下列命令安装开发分支，复现实验时请另行记录实际提交编号。

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("pak", quietly = TRUE)) install.packages("pak")
pak::pak(c("anhuikylin/ProtVisDatabase@a58ab605f9d3bd08a2f7db21202b6e129e12446c",
           "anhuikylin/ProtVis@dev"))
```

重启 R，在可写的项目目录中启动软件。

```r
packageVersion("ProtVis")
packageVersion("ProtVisDatabase")
packageDescription("ProtVis")[["RemoteSha"]]
library(ProtVis)
run_ProtVis()
```

## 2. 选择输入

- 复现论文时，进入 **Project init → New project**，在 **Built-in example** 选中 **Maxquant_Export.xlsx**，点击 **Load selected built-in example**。请核对文件名，另一个 MaxQuant_output.xlsx 是不同示例。系统将建立包含 30 个样本的项目。该示例已经从 MaxQuant 校正后的报告离子强度开始，无需重新搜库、再次初始化或上传补充表。
- 分析自己的数据时，进入 **Project init → Data input**，选择来源与数据层级，上传定量表和样本表。样本表的 sample_id 应与数据列名一一对应，group 指定比较组。点击 **Validate and preview**，核对后点击 **Start new project with preview**。如需配置更多分析选项，可在相应分析页面展开 **Show additional analysis tools**。

### 可选核对 MaxQuant 过滤结果

加载 Maxquant_Export.xlsx 后，默认过滤已经完成，可直接进入 Within-group Processing。若要核对，进入 **Pre-processing → MaxQuant Output Preparation**，点击 **LOAD DATA**，保留三项勾选，点击 **REPORT**。原表 12,689 行，Only identified by site 为 228 行，Reverse 为 184 行，Potential contaminant 为 48 行。标记有重叠，按行去重共剔除 389 行，保留 12,300 行。界面显示的 31 列包含 ID 和 30 个样本。

如需重新过滤，请在组内处理前点击 **REMOVE**。每次都从原表计算，重新过滤后须重跑下游分析。若旧版提示缺少原始标记，已加载上述示例且矩阵为 12,300 行时，可直接继续第 3 步。

## 3. 依次运行四项预处理

进入 **Pre-processing**。每一步均在所在页面运行。等出现完成提示后，再进入下一页。每页可在 **Result** 中选择结果，点击 **Download CSV** 下载完整表格。支持绘图的结果可直接下载 PDF。

| 页面 | 按钮 | 论文数据的处理方式 |
|---|---|---|
| Within-group Processing | Run Within-group processing | 三个重复中至少两个检出时保留该组，用已检出重复的平均值补足缺失值。查看 Intensities，对应 S4 |
| Data Transformation | Run Transformation | 对报告离子强度进行尺度转换及 log₂ 转换 |
| Data Imputation | Run Imputation | KNN，随机种子 12345。最终为 11,050 个蛋白和 30 个样本，对应 S5 |
| Data Normalization | Run Normalization | 样本中位数中心化，按蛋白平移，并将原始缺失位置还原为基线 1，对应 S6 |

内置数据的这些设置用于复算论文结果。对自己的矩阵，请根据页面中的实际参数和输入尺度选择方法。重新执行已完成的预处理步骤会使依赖它的后续结果失效，需要依次重算。

### 检查进度与恢复分析

在 **Data summary → Project Dashboard** 中核对当前矩阵与流程状态。论文示例在转换后有 11,051 行，KNN 填补后剔除一个反向库条目，剩余 11,050 个蛋白。完成前四步时应为 30 个样本、11,050 个蛋白，且前四项均为 complete。100% 数据完整度表示当前矩阵没有缺失值，不能据此推断原始数据没有缺失。

如需自动继续余下分析，点击 **RESUME WORKFLOW**。恢复会跳过已完成且仍有效的步骤。旧项目如果出现填补失效而归一化已完成，软件将尝试从该项目的转换检查点重新填补，再计算后续结果。如相应检查点缺失，请重新加载原示例，按第 3 节顺序运行。只需逐项查看结果时，继续按下面的菜单操作即可。

## 4. 统计蛋白与检查样本

- **Data summary → Protein abundance → Protein counts**。在完成 Within-group Processing 后，选择 Before imputation、Count by = group、Detected in at least N replicates，N = 1。取消 Treat zero as missing，勾选 Input represents identification evidence。点击 Calculate。图 4C 统计每组至少一个重复中有定量值的唯一蛋白，分组顺序为 Root VE、V1–V2、V4，Shoot VE–V2、V4–V8。B73 为 9761、9760、9760、9761、9760，Y12 为 8861、8865、8836、8850、8820。点击 Download PDF 下载单图，Count table 下载组统计。
- **Data summary → Protein abundance → Cumulative abundance**。选择 Before imputation 和 Linear。若 Rank by 选择 genotype、Across samples 选择 Observed mean，软件对每个蛋白在同一材料有观测值的样本中取算术平均，排除无正丰度的蛋白，再按均值从高到低计算累积占比。点击 Calculate，B73 和 Y12 分别保留 9,762 和 8,866 个蛋白，前 1,000 个蛋白分别占 13.80% 和 13.86%。若 Rank by 选择 sample_id，点击 Calculate 后得到 30 条按样本独立排序的曲线。点击 Calculated PDF 或 Ranked proteins 导出当前计算。批量导出中的 S4_by_accession.pdf 和 S4_by_sample.pdf 分别对应这两种口径。
- **核对历史图 4D**。在同一页展开 Figure 4D reference · PDF coordinates，上传本地验证包中的 `Figure4D_extracted_30curves_from_origPDF.csv`，点击 Reference PDF 重绘，点击 Path audit 下载核对表。First_matching_ID 是与该曲线坐标完全一致的第一条曲线编号。历史文件的 30 条路径仅有 6 组不同的坐标，每组重复 5 次。坐标没有样本名或蛋白 ID，Rank 为反演的近似值，指定排名处的占比由线性插值得到。参考图独立于当前矩阵，不参与统计和批量分析导出。
- **解释限制**。历史路径前 1,000 位约占 74.1%–82.6%，S4 按样本计算为 16.2%–30.2%。如采用 S4 结果投稿，请同步修改图注、方法和关于少数蛋白占主要信号的结论。若要验证原图，需找回原始丰度列、过滤规则及样本映射。
- **Data summary → Overview**。保留 **PCA subsets = Auto**，勾选 **Calculate UMAP**，点击 **Run PCA, UMAP and correlation**。依次查看 Pearson、Root、Shoot 和 UMAP。选择 **Result → Pearson** 查看图 4J。30 × 30 矩阵按 B73、Y12 排列，各自先 Root 后 Shoot，同一时期的三个重复相邻。点击 **Download PDF** 或 **Download CSV** 导出。Figures.zip 中的 Fig4J_Pearson.csv 与热图顺序一致，S7.csv 保留原始顺序。色标范围为 −0.5 至 1.0，低于下限的数值在图中显示为最深蓝色，CSV 保留原值。Root 的 PC1 和 PC2 方差解释率为 43.1% 和 12.6%，Shoot 为 47.2% 和 18.9%。分组织比例可在整套结果的 Figures.zip 中核对。

## 5. 差异蛋白及富集分析

进入 **Downstream analysis**。

1. **DEP analysis**。保留 **Dataset default**，绝对 log₂FC 阈值为 1，FDR 阈值为 0.05。不上传比较表。点击 **Run Differential analysis**，选择 Counts。按 B73 减 Y12 的方向，Root VE、V1–V2、V4 及 Shoot VE–V2、V4–V8 五组的差异蛋白总数依次为 3,602、3,666、3,805、3,735、3,729。使用其他数据时可选 Welch 或 limma。批量 limma 比较表使用 contrast、numerator、reference 三列。
2. **Enrichment analysis**。内置示例保持背景上传框为空，点击 **Run KEGG enrichment**。选择 Significant 查看 32 条显著富集记录。自己的数据需上传包含 t2g.kegg（TERM、GENE）和 t2n.kegg（TERM、NAME）两张表的工作簿。
3. **GSEA analysis**。论文示例保留内置基因集，置换次数设为 50000，点击 **Run GSEA**。Scores 对应 S12 的六项检验，Hits 对应 S13，选择发育时期可查看运行富集曲线。自定义 GMT 每行使用制表符分隔基因集名、描述和成员 ID，ID 须与定量矩阵匹配。KEGG 和 GSEA 均依赖差异分析，两者可以交换顺序。
4. **Correlation network** 为可选分析。在本页设置相关系数绝对值阈值和最大节点数，运行后分别查看 Nodes 和 Edges。

## 6. 保存与下载

- **Project init → Save and restore** 可保存当前检查点、恢复最近一次检查点或载入可信 RDS。需要保留全部阶段历史时，可在 **Data summary → Dataset explorer** 下载 Project with stage history。
- **Toolkits → Release data** 中的 **Download results and figures** 汇总已完成的分析。使用论文默认设置完成上述步骤后，压缩包中的 Figures.zip 包含论文蛋白组分析图和绘图数据。也可分别下载 Dataset RDS、Analysis report 和 Project archive。

## 7. 解释边界

论文示例保留了历史的缺失值基线和 GSEA 名义 P 值算法。单组检出时的差异估计受基线影响，且基因型与标记体系存在混杂。按观察方向选尾、以全部置换为分母的 P 值可能高估显著性。自定义基因集采用双侧绝对 ES 检验。额外代谢物、表型测量和实验照片需要各自的原始材料。
## 8. 文章主图（Figures 1–6）与菜单/导出对照表

下表总结 ProtVis v0.9.16 软件菜单、R 接口函数与 `Figures.zip` 批量导出文件的对应关系（示意框架图与实验照片不在自动绘图范围内）：

| 主图 / 子图 | 对应内容 | Shiny 菜单 / R 函数入口 | `Figures.zip` 对应输出 |
| :--- | :--- | :--- | :--- |
| **Figure 1** | 工作流总览、四组学整合（Transcriptomics / Metabolomics / Genomics / Epigenomics）及功能/PTM 分析 | `Multi-omics` 菜单；R 接口 `integrate_multi_omics_table()`、`multi_omics_integrator_ui/server()` | 可在界面导出整合结果表（CSV）与图（PNG） |
| **Figure 2** | Raw → mzML 转换与多软件检索接入、标准化 `ProtVis_dataset` 构建 | `Project init → Data input`；R 接口 `protvis_detect_raw_converter()`、`protvis_convert_raw_to_mzml()` | `ProtVis_dataset` RDS 与质控日志 |
| **Figure 3A–B** | `ProtVis_dataset` 标准化数据结构与三模式断点恢复（Resume / Inspect / Revise） | `Project init → Save and restore`、`Data summary → Project Dashboard`、`Dataset explorer` | 检查点文件与带阶段历史的 Project archive |
| **Figure 4C–D** | 蛋白检出计数（4C）与累积丰度曲线（4D） | `Data summary → Protein abundance → Protein counts / Cumulative abundance` | `Fig4C-H_QC.pdf`、`Fig4C_counts.csv`、`Fig4D_cumulative.csv`、`S4_by_accession.pdf`、`S4_by_sample.pdf` |
| **Figure 4E–H** | 填补前后（4E–4F）与归一化前后（4G–4H）质控分布 | `Pre-processing → Data Imputation / Data Normalization`（对应 S4/S5/S6） | `Fig4C-H_QC.pdf`、`S4.csv`、`S5.csv`、`S6.csv` |
| **Figure 4I** | B73 与 Y12 跨组织/发育时期 UMAP 降维 | `Data summary → Overview`（勾选 `Calculate UMAP`） | `Fig4I_UMAP.pdf`、`Fig4I_UMAP.csv` |
| **Figure 4J** | 30 × 30 样本 Pearson 相关性热图（色标 −0.5 至 1.0） | `Data summary → Overview → Result → Pearson` | `Fig4J_Pearson.pdf`、`Fig4J_Pearson.csv`、`S7.csv` |
| **Figure 5A–C** | 分组织 PCA（5A）、差异蛋白计数（5B）与 KEGG 富集（5C）；Root 对应 Fig S2A–C | `Data summary → Overview`、`Downstream analysis → DEP analysis / Enrichment analysis` | `Fig5A_PCA.pdf`、`Fig5B_DEP.pdf`、`Fig5C_KEGG.pdf`（及 `FigS2A/B/C` 与对应 CSV） |
| **Figure 5D–F** | GSEA 汇总表（5D）与运行富集曲线（5E：`M00039`；5F：`M00137`；Fig S3：`map00940`） | `Downstream analysis → GSEA analysis`（置换 50,000 次） | `Fig5D_GSEA.pdf`、`Fig5E_GSEA.pdf`、`Fig5F_GSEA.pdf`、`FigS3_GSEA.pdf`、`GSEA_hits.csv` |
| **Figure 6A/B/D/E/H** | 叶片木质部导管、水力导度与抗旱表型统计图（含 Fig S7A–B；需提供外部表型原始表） | `Toolkits → Release data`；R 接口 `protvis_export_figures()` | `Fig6_S7_traits.pdf`、`Traits_raw.csv`、`Traits_summary.csv`（以及需外部代谢物表的 `FigS4–S6`） |
