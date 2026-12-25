# 依赖检查与隔离重建 / Environment checks

在仓库根目录运行。先按 README 安装依赖，再检查 [56 项版本快照](packages.tsv)。严格检查只读取本机环境，版本不同或 DESeq2 加载产生警告时返回非零退出码。快照用于核验，无法自动安装所有历史版本。

Start at the repository root after installing dependencies. The offline checker compares 56 package versions and treats load warnings as errors. The snapshot verifies versions but does not install historical releases.

~~~sh
Rscript --vanilla scripts/check_env.R
~~~

## 同名函数警告 / Import conflict

本次实测的 Windows 二进制环境中，S4Arrays 1.14.3 与 DelayedArray 0.40.0 导出的 makeNindexFromArrayViewport 函数体不同。SummarizedExperiment 1.44.0 在加载时导入两者，后者覆盖前者。DelayedArray 在 NAMESPACE 中重新导出了从 S4Arrays 导入的函数。使用当前 S4Arrays 从同版本源码重建 DelayedArray 后，两项导出一致。

Use the following repair only for the tested conflict on R 4.6.2 with S4Arrays 1.14.3. Rebuilding the pure-R DelayedArray 0.40.0 against the installed S4Arrays refreshes its re-export. No installed system package is replaced. If the initial check passes, skip the rebuild.

## Windows PowerShell

只在首次修复时运行重建命令。脚本从原 Bioconductor 镜像下载源码，验证 SHA-256 后安装至新建的 .array-lib。若目录已存在，脚本停止以防覆盖。也可以将已下载的 DelayedArray_0.40.0.tar.gz 路径作为唯一参数传入。校验失败请停止并核对来源。

Run once. The installer checks the source SHA-256 and refuses to overwrite an existing .array-lib. An optional local archive path enables offline installation.

~~~powershell
Rscript --vanilla scripts/rebuild_array.R
~~~

此后每次新开终端时，在项目根目录启用局部库。原有自定义 R_LIBS 路径保留在后面。关闭终端后设置自动失效。若检查通过，再在同一终端执行分析。

Activate in each new shell. Run analysis in the same shell after the check passes. Closing the shell restores the previous environment.

~~~powershell
$env:R_LIBS = (@((Resolve-Path .array-lib).Path, $env:R_LIBS) | Where-Object { $_ }) -join ';'
Rscript --vanilla scripts/check_env.R
~~~

如果 R 在中文路径上报编码错误，可先在当前 PowerShell 进程设置以下变量。For path encoding errors in the tested Windows setup, use the following process-local settings.

~~~powershell
$env:LANG = 'en_US.UTF-8'
$env:LC_ALL = 'en_US.UTF-8'
~~~

## 验证范围 / Validation

- 严格检查在主进程和一个 PSOCK 工作进程加载 DESeq2，核对实际库路径和三个命名空间中的函数。The checker loads DESeq2 in the main process and a PSOCK worker and checks bindings and library paths.
- 版本和构建分别记录。缓存标识加入三个包 R 代码数据库的 SHA-256。即使版本号相同，重新构建也可能触发新一轮计算。请保留旧缓存，并为新版本预留空间。The batch key includes three package database hashes. Existing checkpoints remain available to the earlier code. New builds may require fresh fits.
- 已验证的对照面板包含 15 个完整拟合及 Col 的三种子集各一个。仅使用可信的旧版缓存，参数依次为计数表、样本表和包含 manifest.tsv 与 RDS 的原版本目录。The regression panel checks 15 full fits and three Col subsets against trusted previous checkpoints. Replace the last argument with the prior version directory.

~~~sh
Rscript --vanilla tests/compare_fits.R study/phase02/prepared/audit_only_all_counts.tsv study/phase02/prepared/all_samples.tsv path/to/previous_version
~~~

[DelayedArray 0.40.0 source](https://mirrors.tuna.tsinghua.edu.cn/bioconductor/packages/3.24/bioc/src/contrib/DelayedArray_0.40.0.tar.gz)

SHA-256  256e3699d8d7012d0af4e19ce7c31119d43d2a1a9811464bd075eb7126c6e63c

