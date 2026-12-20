"""Render only a fully verified run. Display rounding never enters scoring."""


def render(result):
    s, r = result["skill"], result["R"]
    spec, checks = result["protocol"], result["checks"]
    days = spec["km_days"]
    rows = []
    for key, label in (("male", "男"), ("female", "女")):
        cells = [label, str(s[key + ".n"]), str(s[key + ".events"])]
        cells.extend(f"{s[f'{key}.km.{day}']:.2%}" for day in days)
        rows.append("| " + " | ".join(cells) + " |")
    heading = " | ".join(f"第 {day} 天" for day in days)
    max_delta = max(v["abs_diff"] for v in checks.values())
    return f"""# NCCTG lung 生存分析示例

**验证通过** · {len(checks)} 项数值核对通过 · 两项输入保护通过 · 两种 PH 检查均已运行

本例仅演示可复现的统计方法，不提供临床结论。数值来自技能的生存分析入口，R 独立复算。
[查看逐项差值、预设容差和依赖版本](results.json)

## 数据与纳入

来源为 R survival {spec['version']} 的 [NCCTG lung]({spec['source']})，原始数据由 Terry Therneau 提供。
全表 SHA-256 为 `{result['data_sha256']}`。

原始 {s['input']} 人，因 time、status 或 sex 缺失排除 {s['excluded']} 人。
纳入 **{s['n']} 人**，其中 **{s['events']} 个事件**、{s['n'] - s['events']} 人删失。未插补，其他列缺失不影响纳入。
time 按天记录。status 的 1 表示删失，2 表示死亡事件。sex 的 1 表示男性，2 表示女性。

## Kaplan–Meier 生存率

![按性别分组的 Kaplan–Meier 阶梯曲线，横轴为天，纵轴为生存率](km.svg)

| 组别 | 纳入 | 事件 | {heading} |
|---|---:|---:|---:|---:|---:|
{chr(10).join(rows)}

按右连续阶梯函数取值，计入当天发生的事件。图中曲线延伸至各组最后一次随访。

## 单变量 Cox 回归

模型为 `{spec['formula']}`，female 为女性指示变量，男性为参照。并列事件用 Breslow 法。
女性相对男性的 HR 为 **{s['hr']:.6f}**，95% Wald CI 为 **{s['ci_low']:.6f} 至 {s['ci_high']:.6f}**。
两端均在对数尺度上使用 1.96 倍标准误计算区间，再取指数。

## 比例风险假设检查

| 实现 | 方法 | 统计量 | p 值 |
|---|---|---:|---:|
| 技能 | 事件时间与 Schoenfeld 残差的 Spearman 秩相关 | ρ = {s['ph_rho']:.6f} | {s['ph_p']:.8f} |
| R | cox.zph，KM 时间变换的得分检验 | χ² = {r['ph_chisq']:.6f} | {r['ph_p']:.8f} |

**两种方法的 p 值不可直接核对。** 仅验证两项检查均返回有效统计量和 p 值。基准通过不代表比例风险假设成立。

## 审核记录

按未舍入数值核对，最大绝对差为 {max_delta:.3g}。计数必须完全一致，生存率容差为 {spec['absolute_tolerance']['km']:g}，HR 和区间端点容差为 {spec['absolute_tolerance']['cox']:g}。

- 去掉 status 编码说明后，程序停止并追问事件和删失各对应哪个值（退出码 3）。
- 将首条 status 改为 9 后，程序拒绝输入并指出列名和非法值（退出码 2）。

[分析脚本](../analyze.py) · [独立 R 脚本](../reference.R) · [预设方案](../protocol.json) · [本地重跑](../README.md#rerun)
"""
