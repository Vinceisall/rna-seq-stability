# RNA-seq Stability Explorer

[English](README.en.md) · [案例复现](study/README.md) · [高级用法](ANALYSIS.md) · [更新记录](CHANGELOG.md)

删去一个生物学重复，哪些差异表达基因仍能检出？每组只留两个重复，结果会改变多少？本工具在每个子集上重新拟合 DESeq2，用显著基因集合、变化方向和效应量回答这些问题。

在拟南芥 GSE107988 的 11 个品系中，每组从 4 个重复减至 2 个时，同向再检出率中位数为 **36.58%**。在全部 671 次主分析拟合中，67 个基因始终显著且方向一致。

| 想做什么 | 从哪里开始 | 可查看的结果 |
|---|---|---|
| 检查安装 | 按下方命令运行模拟示例 | 61 项任务，244 条阈值记录 |
| 分析自己的两组计数 | [输入格式与 R 接口](ANALYSIS.md) | 任务指标、基因频率、样本影响 TSV |
| 查看拟南芥案例 | [下载离线 HTML 报告](https://github.com/Vinceisall/rna-seq-stability/releases/download/v2.0.0/RNA-Seq-Stability-Explorer.html) 后用浏览器打开，或按[案例说明](study/README.md)构建 | 双语离线图表和基因查询 |

源码包与 HTML 分开提供。浏览报告无需安装 R。报告显示构建时的案例数据，更换输入后请查看新生成的 TSV。

![GSE107988 离线报告总览](docs/images/overview.png)

## 先运行模拟示例

在项目根目录执行。实测环境为 Windows x64、R 4.6.2、DESeq2 1.54.2。首次安装时在 R 控制台运行以下命令。

~~~r
if (!requireNamespace("BiocManager", quietly=TRUE))
  install.packages("BiocManager", repos="https://cloud.r-project.org")
BiocManager::install("DESeq2", version="3.24")
packageVersion("DESeq2")
~~~

首次分析前，可运行 Rscript --vanilla scripts/check_env.R 核对版本与并行环境。遇到同名函数导入警告时，按 [依赖检查与隔离重建](docs/reproducibility.md) 处理。

如果终端提示缺少 DESeq2，先在同一终端执行下面的命令。若输出的库路径与 RStudio 中不同，请在终端所用的 R 中安装，或在启动前设置 R_LIBS。安装完成后再试一次。单独生成任务清单无需加载 DESeq2。

~~~sh
Rscript -e "print(.libPaths()); print(packageVersion('DESeq2'))"
~~~

在终端执行以下命令。示例有 500 个模拟基因和 8 个样本，不能用于生物学推断。

~~~sh
Rscript scripts/plan.R examples/counts.tsv examples/samples.tsv results/plan
Rscript scripts/batch.R examples/counts.tsv examples/samples.tsv results/cache 2 ALL
Rscript scripts/summarize.R examples/counts.tsv examples/samples.tsv results/cache results/summary
Rscript tests/example.R results/summary
~~~

先打开 results/summary/stability.tsv，筛选 alpha 为 0.05 的三行。median_retention 越低，完整组显著基因在减少样本后越难再次显著且方向一致。strict 统计该模式下每次均满足条件的基因数。查看 influence.tsv 可定位删去后名单变化最大的样本。低一致性本身不能作为剔除样本的依据。

## 换用自己的数据

- 参照 [计数表](examples/counts.tsv) 和 [样本表](examples/samples.tsv)，使用制表符分隔。gene_id 唯一，其他列为非负整数原始计数。样本编号与 sample_id 一一对应，样本表可以乱序。
- 默认每个品系的 reference 和 low_nitrate 各至少 4 个独立重复，正值表示后者相对前者上调。多品系添加 line。其他条件名称见 [R 接口](ANALYSIS.md)。模型只包含条件，配对、批次及交互效应需要另行设计。
- 将命令中的两个输入路径替换为自己的文件。中断后可重发 batch 命令。内存有限时将 2 改为 1。同一缓存只启动一个调度程序。计划和汇总目录请使用新路径。仅加载自己生成的可信缓存。
- 默认在完整组固定至少 4 个样本计数达到 10 的基因，重新拟合各子集。每个 4 对 4 分组产生 1 次完整拟合、8 次逐一留出、16 次 3 对 3 和 36 次 2 对 2。样本增加会使组合数迅速增长。

~~~mermaid
flowchart LR
  A[计数矩阵与样本表] --> B[校验与分组]
  B --> C[固定过滤与子集枚举]
  C --> D[去重与 DESeq2 拟合]
  D <--> E[版本化缓存与校验]
  D --> F[稳定性与影响度 TSV]
  F --> G[GSE107988 专用分析]
  H[GO 与 TAIR 注释] --> G
  G --> I[静态图与离线 HTML]
~~~

## GSE107988 的结果

以拟南芥根组织 1 mM 相对 10 mM KNO₃ 为例。11 个主分析品系共 88 个生物样本。下表按全部子集任务计算中位数，阈值为每次拟合的 BH 校正值小于 0.05。

| 重采样 | 任务数 | 同向再检出率中位数 |
|---|---:|---:|
| 逐一留出 | 88 | 78.88% |
| 3 对 3 | 176 | 66.62% |
| 2 对 2 | 396 | 36.58% |

11 个完整组共同显著且同向的 996 个基因中，67 个在全部 671 次主分析拟合中均满足条件，28 个上调，39 个下调。各子集共享样本，结果衡量本数据集内的稳定性。独立验证仍需其他实验。

![火山图界面](docs/images/volcano.png)

67 个候选基因单独进行 GO 检验时，3,030 项均未通过组内 BH 0.05 阈值，最小校正值约为 0.3906。气泡图展示命中条目。五组联合校正属于探索性分析，不能据此宣称这 67 个基因单独检验显著。

![GO 检验与校正选择](docs/images/go.png)

通用流程输出 TSV。生成上图所示的双语 HTML 需要运行 [完整案例](study/README.md)。旧版单品系流程保留在 [原版教程](LEGACY.md)。

## 自检与许可

~~~sh
Rscript tests/stability.R
Rscript tests/dependencies.R
Rscript tests/batch.R
Rscript tests/analysis.R
~~~

[环境记录](docs/environment.txt) 保存实测版本及输入和脚本摘要。代码采用 [MIT](LICENSE) 许可。原始数据来自 [NCBI GEO GSE107988](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107988)，引用和注释来源见 [案例说明](study/README.md)。
