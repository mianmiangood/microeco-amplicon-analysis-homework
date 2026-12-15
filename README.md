# Microeco Amplicon Analysis：官方示例复现项目

本项目使用 Nature Protocols 论文给出的 `microeco_protocol_v1` 官方代码与示例数据，实际执行了扩增子经验分析部分。当前没有使用任何虚构的项目数据。

- 交互式 HTML 报告（推荐直接打开）：[reports/microeco_amplicon_report.html](reports/microeco_amplicon_report.html)
- 主报告：[reports/microeco_amplicon_report.md](reports/microeco_amplicon_report.md)
- 复现核验：[reports/reproduction_check.json](reports/reproduction_check.json)
- 关键统计摘要：[results/summary](results/summary)
- 官方运行输出：[results/official_run/Output/1.Amplicon](results/official_run/Output/1.Amplicon)
- 逐步运行日志：[reports/official_run](reports/official_run)
- 官方源码与数据：[vendor/microeco_protocol_v1](vendor/microeco_protocol_v1)
- 当前官方教程：[vendor/microeco_tutorial](vendor/microeco_tutorial)

## 环境

由于 R 的 `readxl`、ZIP 和 PNG 设备在当前中文工作路径下会产生路径编码错误，实际可运行环境放在纯英文路径：

- R：`C:\microeco_runtime\R-4.6.2\bin\x64\Rscript.exe`
- 额外 R 包库：`C:\microeco_runtime\library`
- 临时目录：`C:\microeco_runtime\temp`
- ASCII 运行目录：`C:\microeco_runtime\protocol_run`

完整软件版本和官方输入 MD5 见 `results/summary/installed_packages.csv`、`environment_manifest.txt` 和 `input_md5.csv`。GitHub 发布版本故意不包含约 87 MB 的 CRAN 安装器、重复的 `protocol_run` 工作副本和本地 R 库，以控制仓库体积并避免提交机器特定文件。

## 版本锁定

- Nature Protocols DOI：`10.1038/s41596-025-01239-4`
- 官方代码提交：`a24f82eec6e4812fdfe86281f32da4b506621008`（2026-12-05）
- 官方教程提交：`2df9bbccb70694230d83fbfbb9447a466beee13d`（2026-12-07）
- 实际运行：R 4.6.2、microeco 2.5.0、file2meco 0.9.1

## 复现范围

实际运行官方 Steps 2–15 与 19–22：导入、预处理、10 种归一化、核心类群、α 多样性、β 多样性、环境关联、多方法差异丰度、方法一致性以及机器学习。

官方 Step 12 在当前 Windows 环境中因 MaAsLin3 对 615 个 ASV 逐个生成的长路径 PNG 超过设备限制而中断。`scripts/12b_recover_diff_remaining.R` 保留中断前的全部结果，只关闭 MaAsLin3 的可选逐特征图，重新得到同一模型表格并完成余下步骤。其余直接运行的官方步骤均正常结束。

官方仓库未随协议代码提供可逐位核对的“金标准”结果表，因此本项目核验的是：原始输入校验、软件版本、官方参数、运行日志、对象维度、137 个静态输出文件名、动态输出族及统计结果之间的内部一致性。不能把这种核验夸大为与发表于论文中的每张图逐像素相同。

Steps 16–18 是对差异丰度方法的模拟基准，不参与经验数据研究结论；Steps 23–31 属于宏基因组和代谢组，不在本次扩增子范围内。
