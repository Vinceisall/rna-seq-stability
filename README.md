# RNA-seq 差异表达结果的样本敏感性分析

本项目用拟南芥根组织 RNA-seq 数据演示逐一留出和等样本量重采样。每轮用选定的样本重新拟合，比较显著基因名单、表达变化方向和效应量。结果可用于判断哪些发现对样本构成更敏感。

## 环境

项目在 Windows 上使用 R 4.6.2、Bioconductor 3.24 和 DESeq2 1.54.1 实测。安装 R 后，在 R 控制台运行以下命令安装依赖。

```r
install.packages("BiocManager", repos = "https://cran.r-project.org")
BiocManager::install("DESeq2")
```

## 获取数据并复跑

从 GEO 下载样本注释和计数压缩包，将它们保存在项目的 `data/raw/` 目录。工作目录设为项目根目录。目录可通过文件管理器创建。

| 下载文件 | 内容 |
| --- | --- |
| [GSE107988_series_matrix.txt.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107988/matrix/GSE107988_series_matrix.txt.gz) | 样本注释，用于确认基因型、处理、重复编号和源文件。 |
| [GSE107988_RAW.tar](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107988/suppl/GSE107988_RAW.tar) | GEO 提供的计数文件包。 |

终端需能调用 `Rscript`。若命令未找到，可将示例中的 `Rscript` 替换为本机 R 安装目录下的可执行文件路径。

```text
Rscript scripts/prepare_gse107988.R data/raw/GSE107988_series_matrix.txt.gz data/raw/GSE107988_RAW.tar data/prepared
Rscript scripts/run_stability.R data/prepared/GSE107988_Col0_counts.tsv data/prepared/GSE107988_Col0_samples.tsv results
Rscript scripts/check_sample_stability.R data/prepared/GSE107988_Col0_counts.tsv data/prepared/GSE107988_Col0_samples.tsv results results/qc
```

第一条命令从 GEO 注释选择 Col-0 根组织样本，将 16 份计数按样本和基因标识配对相加，生成 8 列基因计数矩阵和分组表。分组表保留每份原始文件的名称和 GEO 样本编号。

第二条命令保留至少在 4 个样本中计数达到 10 的基因，并复用同一基因集合进行全部 9 轮分析。DESeq2 以 10 mM 为参照，采用 Wald 检验和 Benjamini–Hochberg 校正，再按校正后 p 值小于 0.05 判定显著。各轮重新估计归一化因子与模型参数。每轮关闭自动独立过滤，保留默认 Cook 距离规则。结果缺失值以 `NA` 保存。

第三条命令对方差稳定化后的计数进行 PCA 和组内距离检查，并计算全样本显著基因在每轮留出中的效应量偏移、Spearman 相关系数和方向反转数。

## 等样本量重采样

在生成计数矩阵和分组表后，可另外运行以下命令。程序会从每组各移除一个样本，穷举全部组合。对于 GSE107988，生成 16 个 3 对 3 的组合，并使用同一套参数和基因集合与全样本结果比较。该命令会单独拟合一次全样本模型，作为本次分析的基准。

```text
Rscript scripts/run_stability.R data/prepared/GSE107988_Col0_counts.tsv data/prepared/GSE107988_Col0_samples.tsv results/balanced balanced
```

`results/balanced/balanced_jaccard_heatmap.png` 展示每个组合与全样本显著基因集合的 Jaccard 相似度，`balanced_jaccard_matrix.tsv` 保存未四舍五入的值。热图以移除的 1 mM 样本为行，以移除的 10 mM 样本为列。`run_summary.tsv` 另外记录两组分别移除的样本和全样本显著基因的绝对效应量偏移中位数。基因检出次数以 16 轮为分母。各轮共用部分样本，适合描述固定样本量下的波动。

## 离线 HTML 报告

完成逐一留出、样本质控和等样本量重采样后，可以生成中文报告。报告包含分析概览、嵌入式图表和基因编号搜索。查询范围是全样本显著基因。

```text
Rscript scripts/render_report.R results results/balanced results/report.html
```

在浏览器中打开 `results/report.html`。图表和基因查询可离线使用。若需要通过报告打开完整 TSV，请保留报告与结果目录之间的相对位置，例如移动时复制整个 `results` 目录。

## 输出与验收

| 文件 | 用途 |
| --- | --- |
| `results/run_summary.tsv` | 每轮的样本组成、显著基因数、缺失校正 p 值数和 Jaccard 相似度。 |
| `results/gene_stability.tsv` | 每个全样本显著基因在 8 轮中仍显著且方向一致的次数，以及绝对效应量偏移的中位数。 |
| `results/all_run_results.tsv` | 九轮的逐基因结果。 |
| `results/jaccard_by_omitted_sample.png` | 各轮显著基因名单与全样本结果的重叠程度。 |
| `results/analysis_info.txt` | 分析规则、R 和依赖包版本。 |
| `results/qc/` | 样本质控表、样本距离矩阵、PCA 和效应量偏移结果。 |

在上述实测环境中，预期生成 33,602 行基因计数和 8 行样本注释。低计数过滤后保留 18,602 个基因，其中 3,609 个在全样本分析中显著。2,192 个基因在八轮留出中始终显著且表达变化方向一致。逐一留出会同时改变样本构成和样本量。解读结果时，请结合表达方向、效应量和样本质控。

## 数据引用

原始数据及实验设计见 [NCBI GEO GSE107988](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107988)。原始研究由 Gaudinier 等发表于 2018 年的 *Nature*。 [Transcriptional regulation of nitrogen-associated metabolism and growth](https://doi.org/10.1038/s41586-018-0656-3)
