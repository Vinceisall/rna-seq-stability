# 更新日志 · Changelog

## 2.0.0 · 待发布 / Unreleased

- 自动测试在批处理前安装并加载 DESeq2，增加 61 项模拟任务的端到端验证。CI installs and loads DESeq2 before batch tests and checks all 61 synthetic fits.
- 增加缺包及加载失败提示与回归测试。Added diagnostics and regression tests for missing packages and namespace errors.
- 论文全量结果对应 2.0.0-rc.2。该版源码 ZIP 的 SHA-256 为 `fb498ea5eb35bf0e21263198d9521939c4e97691544a86b25d4f94ee85878880`。分析脚本摘要变更会生成新的缓存目录，请保留原缓存。The full case study used rc.2. The updated script hashes select a new cache directory. Keep the original checkpoints.

## 2.0.0-rc.2 · 本地候选版 / Local release candidate

- 新增 56 项依赖版本核对、并行加载检查及 DelayedArray 隔离重建。Added offline dependency checks, worker validation and an isolated rebuild.
- 缓存标识加入三个依赖的构建摘要。升级后首次运行会重新计算。Cache keys now include three package build hashes. Prior caches will not be reused.
- 增加 18 个真实模型对照测试。Added an 18-fit regression panel.

## 2.0.0-rc.1 · 本地候选版 / Local release candidate

- 新增多品系任务规划、输入校验和成对标签敏感性分析。Added multi-line planning, input validation and paired label comparisons.
- 支持模型去重、并行计算、断点恢复与摘要校验。Added deduplication, parallel fits and verified restart.
- 新增四档阈值、单样本影响度、方向反转和无显著结果的回归测试。Added four thresholds, influence metrics and tests for reversals and empty selections.
- 新增 GSE107988 案例、GO 分析、19 张图及离线双语报告。Added a reproducible case study, GO analysis, 19 figures and a bilingual offline report.
- 新增模拟样例、中英文指南及核心测试工作流。Added synthetic data, bilingual instructions and a core test workflow.

## 早期版本 · Earlier implementation

原有单品系脚本仍可从 [旧版说明](LEGACY.md) 查阅。The original single-line workflow remains available.
