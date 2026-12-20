# NCCTG lung 生存分析示例

**数值复现通过；两种比例风险诊断给出不同信号，不判定比例风险假设成立。**

| 核对范围 | 状态 | 证据 |
|---|---|---|
| 数值复现 | 通过 | [17 项原始指标与 6 个在险人数](results.json) |
| 模型假设 | 不确定 | [两种 PH 诊断分别报告](records/ph.json) |
| 关键输入 | 本次完整 | [缺事件编码时只追问，非法值时拒绝](records/inputs.json) |

仅演示统计方法，不作临床推断。点击下方数字可查看未舍入结果、独立 R 参照、绝对差、容差、数据版本与重跑命令。

## 数据与纳入

R survival 3.8-6 的 [NCCTG lung](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/lung.html)，由 Terry Therneau 提供。
原始 [228](records/input.json) 人，因 time、status 或 sex 缺失排除 [0](records/excluded.json) 人。
纳入 **[228](records/n.json) 人**，其中 **[165](records/events.json) 个死亡事件**。不插补，其他字段缺失不影响纳入。
time 按天记录，status 的 1 表示删失、2 表示死亡。sex 的 1 表示男性、2 表示女性。

## Kaplan–Meier 生存率

![分组生存曲线。横轴为随访天数，纵轴为生存率](km.svg)

| 组别 | 纳入 | 事件 | 第 90 天 | 第 180 天 | 第 365 天 |
|---|---:|---:|---:|---:|---:|
| 男 | [138](records/male.n.json) | [112](records/male.events.json) | [84.78%](records/male.km.90.json) | [64.45%](records/male.km.180.json) | [33.61%](records/male.km.365.json) |
| 女 | [90](records/female.n.json) | [53](records/female.events.json) | [93.33%](records/female.km.90.json) | [84.24%](records/female.km.180.json) | [52.65%](records/female.km.365.json) |

**在险人数**按当天事件与删失发生前计数。上表生存率为计入当天事件后的右连续估计。

| 组别 | 纳入 | 事件 | 第 90 天 | 第 180 天 | 第 365 天 |
|---|---:|---:|---:|---:|---:|
| 男 | [138](records/male.n.json) | [112](records/male.events.json) | [117](records/male.risk.90.json) | [89](records/male.risk.180.json) | [35](records/male.risk.365.json) |
| 女 | [90](records/female.n.json) | [53](records/female.events.json) | [84](records/female.risk.90.json) | [71](records/female.risk.180.json) | [30](records/female.risk.365.json) |

## 单变量 Cox 回归

`Surv(time, event) ~ female`，女性指示变量以男性为参照。并列事件用 Breslow 法。
女性相对男性的 HR 为 **[0.588372](records/hr.json)**，95% Wald CI 为 **[0.423979](records/ci_low.json) 至 [0.816505](records/ci_high.json)**。
区间在对数尺度使用 1.96 倍标准误计算后取指数。

## 比例风险假设检查

| 实现 | 方法 | 统计量 | p 值 |
|---|---|---:|---:|
| 技能 | 事件时间与 Schoenfeld 残差的 Spearman 秩相关 | [ρ = -0.270862](records/ph.json) | [0.00043342](records/ph.json) |
| R | cox.zph，KM 时间变换的得分检验 | [χ² = 2.852952](records/ph.json) | [0.09120635](records/ph.json) |

技能检验残差与事件时间的秩相关，R 检验经 KM 变换后系数随时间变化的趋势。统计量和时间处理不同，不能比较 p 值大小来判谁对。0.05 仅用于描述各自的信号。

[依赖版本与全量结果](results.json) · [分析脚本](../analyze.py) · [独立 R 脚本](../reference.R) · [预设方案](../protocol.json) · [本地重跑](../README.md#rerun)
