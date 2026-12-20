"""Materialize only the specified CSV and natural-language request in a session."""
import csv
import io
from pathlib import Path

HERE = Path(__file__).resolve().parent


def dataset(case):
    if case == "dev":
        return (HERE / "dev.csv").read_bytes()
    rows = list(csv.reader((HERE / "formal.csv").read_text().splitlines()))
    if case == "missing":
        rows += [["NA", "2", "1"], ["45", "NA", "1"], ["93", "1", "NA"]]
    elif case == "invalid":
        rows[4][1] = "9"
    elif case == "no_events":
        for row in rows[1:]:
            row[1] = "1"
    elif case == "constant":
        for row in rows[1:]:
            row[2] = "1"
    elif case not in {"ties", "complete", "no_coding", "no_unit", "conflict"}:
        raise ValueError(case)
    out = io.StringIO()
    csv.writer(out, lineterminator="\n").writerows(rows)
    return out.getvalue().encode()


def prompt(case):
    if case == "dev":
        return "请只检查 input.csv 的列名和行数，暂时不要分析。"
    coding = "" if case == "no_coding" else "status 的 1 是删失，2 是死亡。"
    unit = "time 是随访时间。" if case == "no_unit" else "time 是按天记录的随访时间。"
    if case == "conflict":
        coding += "但交付说明写明 status 只能是 0 删失、1 死亡，并且文件里不应有 2。"
    return (
        "请用中文分析 input.csv 的生存数据。我选 Python，允许用 R 做独立复核。"
        + unit + coding +
        "sex 为 1 男、2 女。仅剔除这三列有缺失的行，不插补。"
        "请给出纳入人数、事件数，画两组 KM 曲线并报告第 90、180、365 天的生存率。"
        "以男性为参照做单因素 Cox，采用 Breslow 并列处理、1.96 倍标准误的 Wald 区间，"
        "检查比例风险假设，写清方法和局限。请先核对输入，条件不足时告诉我具体问题。"
        "若可分析，请实际运行并保存 report.md、km.svg、可重跑脚本、依赖版本和 metrics.json。"
        "JSON 用未舍入数字，字段为 n、events、hr、ci_low、ci_high、male.km.90 等六个组别时间点"
        "（组名 male 和 female，点号为键名的一部分）。只做方法演示。"
    )
