# NCCTG lung 生存分析公开基准

[看示例报告](example/report.md) · [本地重跑](#rerun) · [怎么看验证结果](#verification) · [逐项结果](example/results.json)

本例验证技能的生存分析计算入口、输入检查和输出，不评价语言模型的自由对话表现。结果仅用于方法演示。

[第二阶段的计算与对话成绩单](../../evaluations/survival/SCORES.md) · [重跑全部计算题及端到端检查](../../evaluations/survival/README.md)

## Rerun

在仓库根目录执行。干净机器只需 Git、支持 Linux 容器的 Docker 和 Compose v2。首次构建需要联网拉取镜像、Python 和依赖，分析容器运行时关闭网络。

```sh
docker compose -f benchmarks/lung/compose.yaml run --rm --build lung
```

- [Dockerfile](Dockerfile) 固定基础镜像摘要、R 4.6.1、survival 3.8-6 和 Python 3.12.11。[requirements.txt](requirements.txt) 仅供本基准使用。
- 已有科学计算环境也可直接执行 `python benchmarks/lung/run.py`。需能从 PATH 调用 Rscript，且 survival 版本必须匹配。示例来自 Linux Docker 实跑，依赖见 [versions](example/results.json)。其他环境与容器之间的跨版本核对按数值容差进行，不能要求文件逐字节相同。
- 新结果在 `benchmarks/lung/out/`，包含 `report.md`、`km.svg` 和 `results.json`。每个链接指向 `records/` 内的逐项证据。缺少事件编码时只保留 `NEEDS_CLARIFICATION` 追问，退出 3。每次清理旧报告，失败时查看标准错误和 JSON 的 error 字段。构建失败时不会运行分析，不能沿用旧结果。示例目录不参与计算。
- CI 在 [checks](../../.github/workflows/checks.yml) 中独立运行同一命令，再读取落盘结果验证。下载 `lung-survival` 工件可查看输出、分析脚本和环境清单。重跑需要完整仓库中的技能代码。

## Verification

**只有退出码 0 且 JSON 的 status 为 PASS 才通过。** 任一必测项缺失、跳过、返回非有限数值或失败都不能通过。原有自检中可选依赖的跳过规则不适用于这个任务。

| 必测项 | 核对方式 |
|---|---|
| 来源和数据 | 检查 survival 版本和导出全表的 SHA-256，再调用技能 |
| 8 个计数 | 原始、排除、纳入、事件，另加男、女各组人数和事件数，必须完全相等 |
| 6 个生存率 | 男、女各组在第 90、180、365 天的右连续 KM，绝对差 ≤ 1e-10 |
| 6 个补充在险人数 | 两组在第 90、180、365 天事件发生前的在险人数，逐项与 R 完全相等 |
| 3 个 Cox 估计 | HR 及 95% Wald CI 上下端点，绝对差 ≤ 1e-7 |
| 曲线和 PH | SVG 含两组曲线。两种 PH 统计量及 p 值均须有效，方法不同，不比较 p 值大小来判谁对 |
| 去掉事件编码 | 同一份 CSV 去掉方案的 status 声明，必须追问哪一个值为事件、哪一个为删失，退出码 3 |
| 非法事件值 | 仅把首行 status 换成 9，必须报告列名与异常值，退出码 2 |

两道反例均走与正例相同的命令行入口。若返回了指标、生成曲线或发生未捕获异常，也会失败。
在 JSON 的 checks 下按指标查找，例如 `female.km.180`、`events` 或 `ci_high`。每项含 skill、R、abs_diff、tolerance 和 ok。比较使用未舍入的数值，不使用相对误差。negative_tests 保存实际响应，versions 记录环境，未安装的间接依赖记作 null。
可执行 `python benchmarks/lung/test_gate.py` 检查核对逻辑能否抓到被篡改的指标、漏项、跳过和非有限值。

## 数据与分析方案

[预先提交的方案](protocol.json) 固定了分析定义和容差。数据来自 Terry Therneau 提供的 [R survival::lung](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/lung.html)（NCCTG，Loprinzi 等，J Clin Oncol 1994;12:601–607）。
[export.R](export.R) 按包内原始行列顺序导出全表，包含列名、无行名、逗号分隔、无引号、缺失记作 NA、LF 换行。校验值针对这些字节。原始数据和 R 包均不随仓库分发。

- time 按天。status 为 1 删失、2 死亡，显式转为 event 0、1。sex 为 1 男、2 女，女性指示变量 female 取 1，男性取 0。仅删除 time、status 或 sex 缺失的行，不插补。先检查非法编码，防止被删除或强制转型掩盖。
- [analyze.py](analyze.py) 使用 [编码检查](../../lib/survival_input.py) 和 [技能引擎](../../vendor/engines/survival.py) 的 km_estimate、cox_fit、proportional_hazards_check。按跳点补齐阶梯顶点后交给 [km_plot](../../vendor/viz/svg_charts.py)。Cox 为单变量 `Surv(time, event) ~ female`，按 PHReg 的 Breslow 方式处理并列时间。置信区间与技能一致，用 exp(β ± 1.96 SE)。
- [reference.R](reference.R) 直接读取包内数据，独立筛选、重编码并调用 survfit 和 [coxph](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/coxph.html)，显式指定 Breslow。它不读取 Python 的分析数据、估计值或示例。单独执行 `Rscript --vanilla benchmarks/lung/reference.R reference.csv` 可导出核对值。
- PH 分别使用技能的事件时间与 Schoenfeld 残差 Spearman 秩相关、R 的 [cox.zph](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/cox.zph.html) 得分检验（KM 时间变换）。两者可以给出不同判断，基准不据此判定模型适用。
