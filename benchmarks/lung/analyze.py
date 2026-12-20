"""Run the published skill on a lung CSV plus its analysis specification."""
import argparse
import json
from pathlib import Path
import sys
import warnings

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from lib.survival_input import encode_event
from scripts import _common as common
from vendor.engines import survival
from vendor.viz.svg_charts import km_plot


def prepare(raw, spec):
    common.require_caliber(spec, ["status"])
    event = encode_event(raw["status"], spec["status"])
    if spec["sex"] != {"male": 1, "female": 2} or spec["time_unit"] != "days":
        raise ValueError("Expected sex 1=male, 2=female and time in days")
    if not raw.sex.dropna().isin([1, 2]).all():
        raise ValueError("sex: expected 1 or 2")
    if not raw.time.dropna().between(0, float("inf"), inclusive="neither").all():
        raise ValueError("time: expected positive finite days")
    fields = ["time", "status", "sex"]
    if spec["complete_cases"] != fields:
        raise ValueError(f"Required fields must be {fields}")
    d = raw[fields].assign(event=event).dropna().copy()
    d["female"] = (d.sex == 2).astype(int)
    d["event"] = d.event.astype(int)
    return d


def steps(km, end):
    # km_plot joins adjacent vertices. Duplicate x at each jump (right continuous).
    t, s = [0.0], [1.0]
    for row in km.iloc[1:].itertuples():
        t.extend([row.time, row.time])
        s.extend([s[-1], row.survival])
    t.append(end)
    s.append(s[-1])
    return {"time": t, "survival": s}


def analyze(raw, spec, svg):
    d = prepare(raw, spec)
    if spec["formula"] != "Surv(time, event) ~ female" or spec["ties"] != "breslow":
        raise ValueError("This skill entry fits one predictor with Breslow ties")
    if not d.event.sum():
        raise ValueError("status: zero events, cannot fit Cox or check PH")
    if d.sex.nunique() < 2:
        raise ValueError("sex: constant covariate, cannot estimate a group contrast")
    values = {"input": len(raw), "excluded": len(raw) - len(d)}
    curves = {}
    for group, sex in spec["sex"].items():
        g = d[d.sex == sex]
        km = survival.km_estimate(g.time, g.event)
        values[group + ".n"] = int(km.at_risk.iloc[0])
        values[group + ".events"] = int(km.n_event.sum())
        for day in spec["km_days"]:
            if day > g.time.max():
                raise ValueError(f"{group}: day {day} beyond follow-up")
            values[f"{group}.risk.{day}"] = int((g.time >= day).sum())
            values[f"{group}.km.{day}"] = float(km.loc[km.time <= day, "survival"].iloc[-1])
        curves[f"{group.title()} (n = {len(g)})"] = steps(km, g.time.max())

    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        fit = survival.cox_fit(d, ["female"]).iloc[0]
        if fit["note"]:
            raise RuntimeError(f"Cox: {fit['note']}")
        ph = survival.proportional_hazards_check(d, "female")
    if fit["n"] != len(d) or ph["n"] != len(d):
        raise RuntimeError("Cox or PH used a different population")
    values.update(n=int(fit["n"]), events=int(fit["events"]),
                  hr=float(fit["hr"]), ci_low=float(fit["ci_low"]),
                  ci_high=float(fit["ci_high"]), ph_rho=ph["rho"], ph_p=ph["p"])
    json.dumps(values, allow_nan=False)
    chart = km_plot(curves, title="NCCTG lung   /   Kaplan-Meier by sex",
                    xlabel="Follow-up (days)", ylabel="S(t)")
    # The vendor template describes optional bands even when none were requested.
    chart = chart.replace("分组生存曲线与置信带", "Kaplan-Meier step curves by sex")
    chart = chart.replace('<svg ', '<svg style="background:white" ', 1)
    svg.write_text(chart, encoding="utf-8")
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("csv", "protocol", "svg"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    spec = json.loads(args.protocol.read_text(encoding="utf-8"))
    try:
        raw = pd.read_csv(args.csv, keep_default_na=False, na_values=["NA", ""])
        values = analyze(raw, spec, args.svg)
    except common.CaliberError:
        return common.fail("Which status code means event and which means censored?",
                           code=common.EXIT_CALIBER, state="needs_clarification", column="status")
    except (ValueError, KeyError) as exc:
        return common.fail(str(exc), code=common.EXIT_INPUT, state="invalid_input")
    return common.emit({"ok": True, "metrics": values})


if __name__ == "__main__":
    sys.exit(main())
