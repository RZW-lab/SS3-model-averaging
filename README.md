# SS3 模型平均与不确定性分析

本仓库包含 3 个情景、每个情景 100 次模拟、每次模拟 9 个候选模型的分析数据和 R 代码。主流程从整理好的 SS3 与 Hindcast 数据开始，计算 9 种权重、模型平均结果、80% 区间和性能指标。综合排名另含基准模型 BM。

## 快速运行

完整克隆仓库或解压到可写目录，保留目录结构。主流程使用 R 自带的包，离线可运行。测试环境为 Windows 11 和 64 位 R 4.5.2。为重现数值结果，建议使用相同的 R 版本。

- Windows 用户可双击 `run_windows.cmd`。启动器依次查找 PATH、R_HOME 和 R 安装注册表。
- RStudio 用户可打开 `SS3-model-averaging.Rproj`，在控制台执行 `source("run_all.R")`。
- 在仓库根目录的终端执行以下命令。

```sh
Rscript --vanilla run_all.R
```

默认最多使用 4 个并行进程。内存有限或本机限制并行进程时，在 RStudio 中执行以下两行。

```r
Sys.setenv(MA_WORKERS = "1")
source("run_all.R")
```

每次运行会重新计算并覆盖 `results/` 下的同名输出。输入与参照表保持不变。分析结束后查看 `results/verification.csv`，609 行的 `mismatches` 均为 0 即通过。脚本遇到缺失输入、重复键或超出容差的差异会报错。请以本次运行最后的完成消息为准。

## 计算流程

| 脚本 | 用途 |
| --- | --- |
| `R/01_check_inputs.R` | 核对 607 个输入文件的校验值、模拟编号和候选模型 |
| `R/03_weights.R` | 从 SS3 与 Hindcast 输入计算 EQW、AIC-Delta、AIC-L、PNW-B、PNW-F、PNW-CPUE、PNW-AGE、POW-CPUE、POW-AGE |
| `R/04_model_average.R` | 读取本次权重，计算加权点估计和混合分布的第 10、50、90 百分位数 |
| `R/05_performance.R` | 将本次估计与 OM 真值、BM 结果按变量和年份匹配，计算误差、覆盖率和排名 |
| `R/06_verify.R` | 按模型、方法、模拟、变量和年份等适用键对齐，逐项比较归档结果 |

`reference/` 是前五批已核对的结果快照。只有最后的核对步骤读取这些文件。数值差异按 `abs(new - ref) / max(1, abs(ref))` 逐值计算，容差为 `1e-10`。R 版本、数值库与优化器的浮点差异可能影响复算，尤其是 POW-CPUE。请保留差异报告并检查运行环境。

## 输出

各情景的文件位于 `results/Scenario1/`、`results/Scenario2/` 和 `results/Scenario3/`。下表以 Scenario1 为例。

| 文件 | 内容 |
| --- | --- |
| `weights/Scenario1_sim001_weights.csv` | 9 个候选模型 × 9 种方法，每次模拟一张 |
| `estimates/Scenario1_sim001_estimates.csv` | 每次模拟 1,341 行，包含点估计、中位数、区间和实际抽样数 |
| `Scenario1_RE.csv` | 按模拟、方法、变量及年份记录点估计和中位数的相对误差 |
| `Scenario1_metrics.csv` | 10 种方法 × 4 个管理量的误差、区间指标和分项排名 |
| `Scenario1_IPS.csv` | 10 种方法的综合排名 IPR 和评分 IPS |

## 复现说明

- `Scenario2/sim048` 沿用原编号，数据来自第 114 次替换模拟。SS3、Hindcast、BM 和配对抽样次数均采用该版本，OM 真值与原情景一致。
- SSB 对应 1950–2023 年，F 对应 1950–2022 年。末年 SSB/SSBMSY 为 2023 年，F/FMSY 为 2022 年。F 沿用原稿记号，表示基于生物量的开发率。
- 每种方法以 20,000 为目标抽样数，按候选模型权重独立四舍五入，正权重模型至少抽取一次，实际总数可略有差异。每种方法用模拟编号设置随机种子。
- 正式分析有 101 次 POW-CPUE 达到 BFGS 迭代上限，仍沿用当次返回的权重，详见运行生成的 `results/iteration_limits.csv`。Scenario2 有 24 次模拟涉及 47 个末年比值协方差矩阵出现负特征值，按原抽样算法截为 0，详见 `results/terminal_covariance.csv`。数值复现与优化收敛是两个不同的核查事项。
- RE 为估计值与真值之差除以真值。主评价使用混合分布中位数，将同一方法、同一变量的模拟与年份合并，MRE 为带符号 RE 的均值，MARE 为绝对 RE 的均值。CP 为 80% 区间覆盖率，MRIW 为区间宽度除以真值后的均值。每个管理量按 MARE、MRE 绝对值和 CP 距 0.8 的绝对偏差升序排名，并列取平均秩。QPR 为三项排名均值，IPR 为四个 QPR 的均值，IPS 为 `100 × [1 − (IPR − 1) / 9]`。

[分析输入字典](data/README.md) · [可选的原始 SS3 数据提取流程](preparation/README.md)

