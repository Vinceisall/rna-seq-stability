# GSE107988 复现指南 · Reproduction guide

本目录只用于固定案例。通用输入见 [主文档](../README.md)。所有命令从仓库根目录运行。完整复现使用 Windows、Microsoft YaHei、支持 Cairo 的 R 4.6.2、Bioconductor 3.24、DESeq2 1.54.2 和 Node.js 24.24.0。Node 脚本使用内置 SQLite，无需 npm 安装。请预留数 GB 存储空间。脚本会更新 study 中的生成文件。

Use the repository root as the working directory. Install R and DESeq2 as in the [English guide](../README.en.md). The tested report build also used Node.js 24.24.0 with built-in SQLite and Windows with Microsoft YaHei and Cairo graphics. Reserve several GB for intermediates. Rerunning overwrites generated case outputs.

建议先完成 [依赖检查与重建](../docs/reproducibility.md)。Check the R environment before starting the full case.

## 1. 准备数据 · Inputs

下载以下文件，按表放置并保留压缩包。Download and retain the archives at these paths.

| File | Destination |
|---|---|
| [Series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107988/matrix/GSE107988_series_matrix.txt.gz) | study/GSE107988_series_matrix.txt.gz |
| [GEO counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107988/suppl/GSE107988_RAW.tar) | study/GSE107988_RAW.tar |
| [GO.db 3.24.0](https://mirrors.tuna.tsinghua.edu.cn/bioconductor/packages/3.24/data/annotation/src/contrib/GO.db_3.24.0.tar.gz) | study/phase06GO/data/GO.db_3.24.0.tar.gz |
| [org.At.tair.db 3.22.0](https://mirrors.tuna.tsinghua.edu.cn/bioconductor/packages/3.24/data/annotation/src/contrib/org.At.tair.db_3.22.0.tar.gz) | study/phase06GO/data/org.At.tair.db_3.22.0.tar.gz |

先在 PowerShell 创建目录，再下载。Create directories before downloading.

~~~powershell
New-Item -ItemType Directory -Force study/phase02/raw,study/phase06GO/data
~~~

下载后解包。保留 208 个单独的 .txt.gz 文件，勿进一步解压。Extract archives once and leave individual counts compressed.

~~~sh
tar -xf study/GSE107988_RAW.tar -C study/phase02/raw
tar -xzf study/phase06GO/data/GO.db_3.24.0.tar.gz -C study/phase06GO/data
tar -xzf study/phase06GO/data/org.At.tair.db_3.22.0.tar.gz -C study/phase06GO/data
Rscript scripts/study.R 2
~~~

## 2. 检查输出 · Verify outputs

入口检查 [注释包 SHA-256](annotations.csv)，再按分组独立拟合。再次运行时校验并复用已有模型。可将进程数改为 1。案例脚本包含固定样本数及结果的回归断言。版本、输入或数值差异触发停止时，请先检查环境和来源。

Open study/phase10/RNA-Seq-Stability-Explorer.html after the final PASS. Use 1 worker if memory is limited. Repeat the same command to resume. The case scripts assert the published design and expected counts. Investigate any mismatch before interpreting results.

| 路径 | 用途 / Purpose |
|---|---|
| phase02/prepared | 技术重复合并、样本质控和冲突表 / Merged counts, QC and conflicts |
| phase04/bench2, phase05 | 模型缓存、版本、摘要 / Fits, versions and checksums |
| phase06/results | 同向再检出、影响度、候选表 / Rediscovery, influence and candidates |
| phase06GO, phase085 | 注释、组内及联合校正 / Annotation, within-set and pooled tests |
| phase07, phase08 | 独立校验函数、PCA 和图形 / Validation helpers, PCA and plots |
| phase10 | 离线报告、内嵌数据核验 / Offline report and payload audit |

## 3. 分析边界 · Interpretation

208 份技术计数合并为 104 份生物样本。SALK_035980 和 SALK_085964C 的 10 mM 第三个重复存在互换式标签冲突，涉及 GSM2885232、GSM2885233、GSM2885336、GSM2885337。主分析排除这两个品系。补充分析分别采用 GEO 标签与文件名，使用两套完整组过滤结果的交集。11 × 61 + 2 × 2 × 61 = 915 个请求，46 个重复请求复用模型，最终为 869 个不同模型。

The 208 technical count files represent 104 biological samples. Two lines have conflicting labels for replicate 3 at 10 mM. The primary analysis excludes both. The two alternative assignments share a fixed gene filter and are sensitivity checks. There are 915 requests and 869 unique fits.

在 11 个完整拟合均有有效校正值的 17,812 个基因中，以单侧超几何检验分析背景命中数为 10 至 500 的 GO 条目。排除 ND 证据。拟南芥注释包提供基因归属，较新的 GO 词表提供名称。3,030 个条目中有 86 个废弃条目。删除后对 E 组其余 2,944 项单独校正仍无显著结果。五组存在重叠，不能视为独立验证。

The background comprises 17,812 genes with valid adjusted P values in every primary full fit. One-sided hypergeometric tests include terms with 10–500 background hits. Gene membership comes from the Arabidopsis package, excluding ND evidence. The newer GO vocabulary supplies labels. Removing 86 obsolete terms leaves 2,944 tests with zero within-set discoveries for E. The five sets overlap.

图 18 使用 phase04 下两份已去除进程号的历史基准表，比较相同的 9 个请求和 8 个模型。Figure 18 uses historical timing and memory measurements from the same nine requests and eight models. It does not measure the current computer.

## 4. 来源 · Attribution

- [GEO GSE107988](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107988) · [Gaudinier et al., Nature (2018)](https://doi.org/10.1038/s41586-018-0656-3)
- [DESeq2, Love et al. (2014)](https://doi.org/10.1186/s13059-014-0550-8) · [Gene Ontology](https://geneontology.org/) · [TAIR](https://www.arabidopsis.org/)
- MIT 适用于仓库代码。第三方数据、注释、软件和字体遵循各自许可。Third-party data, annotations, software and fonts remain subject to their own terms.
