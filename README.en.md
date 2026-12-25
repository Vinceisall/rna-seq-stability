# RNA-seq Stability Explorer

[中文](README.md) · [Reproduce the case study](study/README.md) · [Changes](CHANGELOG.md)

How many differential expression calls survive when a replicate is removed? This tool refits DESeq2 on every subset and compares the significant gene lists, directions and effect sizes against the full fit.

Across 11 Arabidopsis lines in GSE107988, the median same-direction rediscovery rate was **36.58%** with two replicates per treatment. A total of 67 genes remained significant in the same direction across all 671 primary fits.

| Goal | Start here | Output |
|---|---|---|
| Verify installation | Run the synthetic example below | 61 tasks and 244 threshold records |
| Analyze two groups | [Input format and R API](ANALYSIS.md) | Task, gene and sample TSV files |
| Explore GSE107988 | [Download the offline HTML report](https://github.com/Vinceisall/rna-seq-stability/releases/download/v2.0.0/RNA-Seq-Stability-Explorer.html) and open it locally or [build the case study](study/README.md) | Offline plots and gene lookup |

The HTML file is a separate artifact. It displays precomputed case results without R. For custom inputs, open the new TSV files.

![Offline case study](docs/images/overview.png)

## Run the synthetic example

The tested setup used Windows x64, R 4.6.2 and DESeq2 1.54.2. Install the dependencies in R and check the installed version against the [environment record](docs/environment.txt).

~~~r
if (!requireNamespace("BiocManager", quietly=TRUE))
  install.packages("BiocManager", repos="https://cloud.r-project.org")
BiocManager::install("DESeq2", version="3.24")
packageVersion("DESeq2")
~~~

Run Rscript --vanilla scripts/check_env.R to check the reference versions and parallel worker. See [environment checks and isolated rebuild](docs/reproducibility.md) for import warnings.

If DESeq2 is missing, run the command below in the same terminal. Check whether RStudio and Rscript use different libraries. Install in the active R library or set R_LIBS before starting R. Planning alone does not require DESeq2.

~~~sh
Rscript -e "print(.libPaths()); print(packageVersion('DESeq2'))"
~~~

From the repository root, run the following commands on the bundled 500 simulated genes and eight samples.

~~~sh
Rscript scripts/plan.R examples/counts.tsv examples/samples.tsv results/plan
Rscript scripts/batch.R examples/counts.tsv examples/samples.tsv results/cache 2 ALL
Rscript scripts/summarize.R examples/counts.tsv examples/samples.tsv results/cache results/summary
Rscript tests/example.R results/summary
~~~

Open results/summary/stability.tsv and select alpha = 0.05. The median_retention column measures how often genes significant in the full fit remain significant with the same direction, summarized across subsets. The strict column counts genes meeting both criteria in every subset of a given size. Inspect influence.tsv for samples whose omission most changes the gene list. This alone does not justify removing a sample.

## Bring your own counts

Use unquoted tab-separated files as in [counts](examples/counts.tsv) and [samples](examples/samples.tsv). Supply unique gene_id values and nonnegative integer raw counts. Sample columns must match sample_id exactly, in any order. Add a line column for multiple lines. Use at least four independent replicates per condition per line. Positive effects indicate higher expression in low_nitrate relative to reference. The design includes condition only. Paired samples, batch effects and interactions require a separate design.

Replace both input paths in all commands. Run one scheduler per cache. Set workers to 1 for lower memory use. Rerun the batch command to resume, using only trusted local checkpoints. Choose fresh directories for plans and summaries. Enumeration grows rapidly with sample size. Filtering retains genes with at least 10 counts in at least four samples of the full group. Each 4-by-4 design generates 61 fits.

~~~mermaid
flowchart LR
  A[Counts and sample sheet] --> B[Validation and grouping]
  B --> C[Fixed filter and subsets]
  C --> D[Deduplication and DESeq2]
  D <--> E[Verified checkpoints]
  D --> F[Stability and influence TSV]
  F --> G[GSE107988 analysis]
  H[GO and TAIR] --> G
  G --> I[Figures and offline HTML]
~~~

## Arabidopsis root case study

The primary analysis compared 1 mM with 10 mM KNO₃ across 11 lines and 88 biological samples. At BH-adjusted P below 0.05, median same-direction rediscovery across tasks declined from 78.88% for leave-one-out (88 tasks) to 66.62% for 3 vs 3 (176) and 36.58% for 2 vs 2 (396).

Of 996 concordant genes across the full fits, 67 passed all 671 primary fits, with 28 up and 39 down. Overlapping subsets measure sensitivity within this dataset. Independent validation requires new data.

![Volcano plot](docs/images/volcano.png)

None of the 3,030 GO tests for the 67 genes passed within-group BH at 0.05. The minimum adjusted P was 0.3906. The bubble plot displays terms with hits. Pooled adjustment across five overlapping sets is exploratory and answers a different question.

![GO analysis](docs/images/go.png)

The general workflow produces TSV files. The bilingual HTML report requires the [GSE107988 workflow](study/README.md).

## Checks and license

~~~sh
Rscript tests/stability.R
Rscript tests/dependencies.R
Rscript tests/batch.R
Rscript tests/analysis.R
~~~

Code is distributed under the [MIT license](LICENSE). See [GEO GSE107988](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107988) and the [case study](study/README.md) for data provenance and third-party terms.
