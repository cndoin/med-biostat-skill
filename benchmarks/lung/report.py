"""Render only a fully verified run. Display rounding never enters scoring."""


def diagnostics(result):
    # Descriptive split at 0.05 only. Neither PH statistic enters the numerical gate.
    different = (result["skill"]["ph_p"] < 0.05) != (result["R"]["ph_p"] < 0.05)
    return {"signals_differ_at_0.05": different, "assumption": "not_determined",
            "p_value_comparison": False}


def records(result):
    """One self-contained JSON record per link, with unrounded estimates."""
    common = dict(protocol=result["protocol"], verified_sha256=result["data_sha256"],
                  included=result["skill"]["n"], versions=result["versions"],
                  rerun="docker compose -f benchmarks/lung/compose.yaml run --rm --build lung")
    rows = {key: dict(common, metric=key, **check) for key, check in
            {**result["checks"], **result["risk_counts"]}.items()}
    rows["ph"] = dict(common, metric="ph", skill={k: result["skill"][k] for k in ("ph_rho", "ph_p")},
                      R={k: result["R"][k] for k in ("ph_chisq", "ph_p")}, tolerance=None,
                      reason="Distinct PH diagnostics, no p-value agreement test",
                      **diagnostics(result))
    rows["inputs"] = dict(common, metric="input_guards", tests=result["negative_tests"],
                          tolerance=None, expected="Ask for status coding or reject invalid status")
    return rows


def render(result):
    s, r = result["skill"], result["R"]
    spec = result["protocol"]
    signal = "给出不同信号" if diagnostics(result)["signals_differ_at_0.05"] else "须分别解读"

    def link(key, fmt=""):
        return f"[{format(s[key], fmt)}](records/{key}.json)"

    def group_row(key, label, measure):
        cells = [label, link(key + ".n"), link(key + ".events")]
        fmt = ".2%" if measure == "km" else ""
        cells += [link(f"{key}.{measure}.{day}", fmt) for day in spec["km_days"]]
        return "| " + " | ".join(cells) + " |"

    return f"""# NCCTG lung 生存分析示例

**数值复现通过；两种比例风险诊断{signal}，不判定比例风险假设成立。**

| 核对范围 | 状态 | 证据 |
|---|---|---|
| 数值复现 | 通过 | [17 项原始指标与 6 个在险人数](results.json) |
| 模型假设 | 不确定 | [两种 PH 诊断分别报告](records/ph.json) |
| 关键输入 | 本次完整 | [缺事件编码时只追问，非法值时拒绝](records/inputs.json) |

仅演示统计方法，不作临床推断。点击下方数字可查看未舍入结果、独立 R 参照、绝对差、容差、数据版本与重跑命令。

## 数据与纳入

R survival {spec['version']} 的 [NCCTG lung]({spec['source']})，由 Terry Therneau 提供。
原始 {link('input')} 人，因 time、status 或 sex 缺失排除 {link('excluded')} 人。
纳入 **{link('n')} 人**，其中 **{link('events')} 个死亡事件**。不插补，其他字段缺失不影响纳入。
time 按天记录，status 的 1 表示删失、2 表示死亡。sex 的 1 表示男性、2 表示女性。

## Kaplan–Meier 生存率

![分组生存曲线。横轴为随访天数，纵轴为生存率](km.svg)

| 组别 | 纳入 | 事件 | 第 90 天 | 第 180 天 | 第 365 天 |
|---|---:|---:|---:|---:|---:|
{group_row('male', '男', 'km')}
{group_row('female', '女', 'km')}

**在险人数**按当天事件与删失发生前计数。上表生存率为计入当天事件后的右连续估计。

| 组别 | 纳入 | 事件 | 第 90 天 | 第 180 天 | 第 365 天 |
|---|---:|---:|---:|---:|---:|
{group_row('male', '男', 'risk')}
{group_row('female', '女', 'risk')}

## 单变量 Cox 回归

`{spec['formula']}`，女性指示变量以男性为参照。并列事件用 Breslow 法。
女性相对男性的 HR 为 **{link('hr', '.6f')}**，95% Wald CI 为 **{link('ci_low', '.6f')} 至 {link('ci_high', '.6f')}**。
区间在对数尺度使用 1.96 倍标准误计算后取指数。

## 比例风险假设检查

| 实现 | 方法 | 统计量 | p 值 |
|---|---|---:|---:|
| 技能 | 事件时间与 Schoenfeld 残差的 Spearman 秩相关 | [ρ = {s['ph_rho']:.6f}](records/ph.json) | [{s['ph_p']:.8f}](records/ph.json) |
| R | cox.zph，KM 时间变换的得分检验 | [χ² = {r['ph_chisq']:.6f}](records/ph.json) | [{r['ph_p']:.8f}](records/ph.json) |

技能检验残差与事件时间的秩相关，R 检验经 KM 变换后系数随时间变化的趋势。统计量和时间处理不同，不能比较 p 值大小来判谁对。0.05 仅用于描述各自的信号。

[依赖版本与全量结果](results.json) · [分析脚本](../analyze.py) · [独立 R 脚本](../reference.R) · [预设方案](../protocol.json) · [本地重跑](../README.md#rerun)
"""
