# 多品系分析与单任务试跑

在仓库根目录运行。依赖 R、DESeq2，现有 scripts/run_stability.R 仍可复现单品系报告。

~~~text
Rscript tests/stability.R
Rscript scripts/plan.R counts.tsv samples.tsv results/plan
Rscript scripts/plan.R counts.tsv samples.tsv results/trial B001_0001
~~~

计数表首列 gene_id，其余列为唯一的样本编号和非负整数计数。样本表需有 sample_id、condition，可选 line（品系）、file_line（按文件标识归属）、status（OK 或 CONFLICT）。用制表符分隔，不加引号，编号不得含逗号。程序按样本编号匹配。默认条件为 low_nitrate 相对 reference。默认每组至少 4 个重复，生成完整组、逐一留出、全部 3 对 3 和 2 对 2 组合。大样本穷举可能占用很多内存。

任务编号只在同一组输入、顺序与参数下有效。included 列始终使用源矩阵列名，归属以 scenario 和 line 为准。primary 为无争议品系，geo 按 line 分组，file 按 file_line 分组。两套补充方案不得作为独立重复。命令行默认每个完整分组分别筛选基因，输出目录内已有同名文件时停止。

通过 R 接口可修改条件、子集大小、过滤参数。以下示例对同一争议品系的两套完整分组分别过滤，再取交集固定用于每次拟合。每次重新估计归一化因子及离散度，执行 Wald 检验和 BH 校正，关闭独立过滤，保留默认 Cook 距离处理。

~~~r
source("R/stability.R")
study <- read_study("counts.tsv","samples.tsv",reference="reference",treatment="low_nitrate")
plan <- make_plan(study,sizes=c(3,2),min_count=10,min_samples=4,shared_filter=TRUE)
head(plan$tasks)
result <- fit_task(study,plan,plan$tasks$task[1])
~~~

只支持两组独立样本、单因素设计。对配对、批次或多因素设计需另行建模。2 对 2 仅用于探索。

## 批量拟合与恢复

在项目根目录使用 R 4.6.2 和 DESeq2。Windows 已测试。最后一个参数必须明确指定任务编号列表或 ALL。下列示例先跑两个任务，第二行执行全部任务并复用有效结果。

~~~text
Rscript scripts/batch.R counts.tsv samples.tsv results/shared 2 B001_0001 B001_0002
Rscript scripts/batch.R counts.tsv samples.tsv results/shared 2 ALL
Rscript tests/batch.R
~~~

批处理入口固定开启共同过滤。上文 plan.R 是独立的单任务入口，默认过滤设置与批处理不同，不能将两者的结果目录混用。每次只在同一输出目录启动一个调度程序。工作进程数可调整，内存紧张时可设为 1。进度按去重后的任务数显示，每批结束更新，预计时间按平均耗时估算，缓存命中率和首次加载会影响估计。

- 版本目录按输入文件、代码校验值、R 与依赖版本及设计生成。manifest.tsv 通过 source_task 映射到对应 RDS。并列的标签方案保留各自的分组行。纳入样本顺序和实际基因掩码都相同且版本相同时才共用模型。
- RDS 保存 key、checksum 和 data。data 以 gene_id 开头，后接 DESeq2 统计量。后续读取时按 manifest.tsv 的每一行关联任务。不要把同一来源的重复记录当作独立观测。
- 每次运行的 run-* 子目录保存请求、执行日志与最终状态。events.tsv 按实际模型记录耗时、进程编号、警告或错误。status.tsv 按请求列出模型状态。中断时可能缺少最后一批日志和最终状态。
- 重发原命令即可恢复。校验通过的结果显示 cached。损坏文件会改名为 invalid-* 并重算，未完成的 pending-* 不参与复用。单项模型错误会记录为 failed，继续其余任务，最终返回非零退出码。修复问题后再次运行。若进程崩溃导致调度退出，同样可以重新启动。
- tests/batch.R 使用临时模拟数据和替代拟合函数验证异常恢复逻辑，不用于生物学结论。
