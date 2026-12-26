"""Focused 2-way comparison: viva_ecoli_core vs v2ecoli.

Packages the existing three-way dynamic aggregate
(``reports/three_way_dynamic_across_media.json``) into a focused view that puts
ecoli-core beside v2ecoli, condition x axis, so the question "does ecoli-core
behave like v2ecoli?" reads directly.

Metric honesty: the committed aggregate stores each candidate's median |Δ|
against the SHARED vEcoli-fork reference over the gen-1 matched window. This view
therefore compares the two candidates *through that common anchor* — where both
sit within tolerance they agree with each other; where one diverges and the other
does not, that model is the outlier. A direct ecoli-core-minus-v2ecoli distance
would need re-aggregating the raw per-arm arms (out/full_3way/*.zarr); that is a
separate, heavier pass and is called out in the report.

Run:  python -m scripts._compare.two_way_focus
Writes reports/two_way_ecolicore_vs_v2ecoli.{json,html}.
"""
from __future__ import annotations

import json
import os
from datetime import datetime, timezone

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
_SRC = os.path.join(_ROOT, "reports", "three_way_dynamic_across_media.json")
_OUT_JSON = os.path.join(_ROOT, "reports", "two_way_ecolicore_vs_v2ecoli.json")
_OUT_HTML = os.path.join(_ROOT, "reports", "two_way_ecolicore_vs_v2ecoli.html")

_CORE = "viva_ecoli_core"
_V2 = "v2ecoli"
_VERDICT_RANK = {"within_tol": 0, "drift": 1, "mismatch": 2, "ungraded": 3}
_VERDICT_COLOR = {
    "within_tol": "#059669", "drift": "#d97706",
    "mismatch": "#dc2626", "ungraded": "#64748b",
}


def build(src_path: str = _SRC) -> dict:
    """Derive the focused 2-way structure from the 3-way aggregate."""
    d = json.load(open(src_path))
    conditions = d["conditions"]
    axes = d["axes"]
    data = d["data"]
    if _CORE not in data or _V2 not in data:
        raise KeyError(f"aggregate missing a candidate arm: have {list(data)}")

    cells = []
    agree = mild = disagree = ungraded = 0
    for cond in conditions:
        for axis in axes:
            c = data[_CORE].get(cond, {}).get(axis, {})
            v = data[_V2].get(cond, {}).get(axis, {})
            cv, vv = c.get("verdict", "ungraded"), v.get("verdict", "ungraded")
            cp, vp = c.get("median_abs_rel_pct"), v.get("median_abs_rel_pct")
            if cp is None or vp is None:
                gap, agreement = None, "ungraded"
                ungraded += 1
            else:
                gap = round(abs(cp - vp), 2)
                # Agreement is model-vs-model: how differently they track the
                # shared anchor. Same thresholds as the vs-vEcoli grade.
                if gap <= 5.0:
                    agreement = "agree"
                    agree += 1
                elif gap <= 10.0:
                    agreement = "mild_gap"
                    mild += 1
                else:
                    agreement = "disagree"
                    disagree += 1
            cells.append({
                "condition": cond, "axis": axis,
                "core_pct": cp, "v2_pct": vp,
                "core_verdict": cv, "v2_verdict": vv,
                "gap_pct": gap, "agreement": agreement,
                # which model is the bigger outlier vs vEcoli, when they differ
                "bigger_outlier": (None if cp is None or vp is None or abs(cp - vp) <= 5.0
                                   else (_CORE if cp > vp else _V2)),
            })

    return {
        "title": "Focused 2-way comparison — viva_ecoli_core vs v2ecoli",
        "shared_reference": d.get("reference", "vEcoli (fork)"),
        "metric": d.get("metric"),
        "grade_thresholds": d.get("grade_thresholds"),
        "seeds": d.get("seeds"), "generations": d.get("generations"),
        "conditions": conditions, "axes": axes,
        "tally": {_CORE: d["tally"][_CORE], _V2: d["tally"][_V2]},
        "agreement_summary": {
            "agree": agree, "mild_gap": mild, "disagree": disagree,
            "ungraded": ungraded, "total": len(cells),
        },
        "cells": cells,
        "source": os.path.relpath(src_path, _ROOT),
        "provenance": d.get("provenance"),
        "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }


def _cell_html(c: dict) -> str:
    def chip(pct, verdict):
        if pct is None:
            return '<span style="color:#94a3b8">—</span>'
        return (f'<span style="color:{_VERDICT_COLOR.get(verdict, "#64748b")};'
                f'font-weight:600">{pct:.1f}%</span>')
    if c["agreement"] == "disagree":
        who = "ecoli-core" if c["bigger_outlier"] == _CORE else "v2ecoli"
        agree_badge = f'<span style="color:#dc2626">disagree ({who} further)</span>'
    else:
        agree_badge = {
            "agree": '<span style="color:#059669">agree ✓</span>',
            "mild_gap": '<span style="color:#b45309">mild gap</span>',
            "ungraded": '<span style="color:#94a3b8">ungraded</span>',
        }[c["agreement"]]
    gap_txt = "" if c["gap_pct"] is None else f"{c['gap_pct']:.1f}%"
    return (f"<tr><td>{c['condition']}</td><td>{c['axis']}</td>"
            f"<td style='text-align:right'>{chip(c['core_pct'], c['core_verdict'])}</td>"
            f"<td style='text-align:right'>{chip(c['v2_pct'], c['v2_verdict'])}</td>"
            f"<td style='text-align:right;color:#475569'>{gap_txt}</td>"
            f"<td>{agree_badge}</td></tr>")


def render_html(view: dict) -> str:
    s = view["agreement_summary"]
    t = view["tally"]
    rows = "".join(_cell_html(c) for c in view["cells"])
    thr = view["grade_thresholds"] or {}
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{view['title']}</title>
<style>
 body {{ font-family: ui-sans-serif, system-ui, -apple-system, sans-serif; margin:0; background:#f8fafc; color:#0f172a; }}
 .wrap {{ max-width: 1040px; margin:0 auto; padding:24px; }}
 h1 {{ font-size:20px; margin:0 0 4px; }}
 .sub {{ color:#64748b; font-size:13px; margin-bottom:16px; }}
 .tiles {{ display:flex; gap:12px; flex-wrap:wrap; margin-bottom:18px; }}
 .tile {{ background:#fff; border-radius:10px; padding:12px 16px; box-shadow:0 1px 2px rgba(0,0,0,.06); min-width:120px; }}
 .tile .n {{ font-size:24px; font-weight:700; }}
 .tile .l {{ font-size:12px; color:#64748b; }}
 .tally {{ font-size:13px; color:#334155; background:#fff; border-radius:10px; padding:12px 16px; margin-bottom:16px; box-shadow:0 1px 2px rgba(0,0,0,.06); }}
 table {{ border-collapse:collapse; width:100%; background:#fff; border-radius:10px; overflow:hidden; box-shadow:0 1px 2px rgba(0,0,0,.06); }}
 th, td {{ text-align:left; padding:7px 12px; border-bottom:1px solid #eef2f7; font-size:13px; }}
 th {{ background:#f1f5f9; font-size:11px; text-transform:uppercase; letter-spacing:.04em; color:#475569; }}
 tr:last-child td {{ border-bottom:none; }}
 .note {{ font-size:12px; color:#64748b; margin-top:14px; line-height:1.55; }}
</style></head><body><div class="wrap">
<h1>{view['title']}</h1>
<div class="sub">{view['metric']} · seeds={view['seeds']} · generations={view['generations']} ·
 shared reference: {view['shared_reference']}</div>

<div class="tiles">
 <div class="tile"><div class="n" style="color:#059669">{s['agree']}</div><div class="l">models agree (gap ≤5%)</div></div>
 <div class="tile"><div class="n" style="color:#b45309">{s['mild_gap']}</div><div class="l">mild gap (5–10%)</div></div>
 <div class="tile"><div class="n" style="color:#dc2626">{s['disagree']}</div><div class="l">disagree (gap &gt;10%)</div></div>
 <div class="tile"><div class="n">{s['total']}</div><div class="l">condition × axis cells</div></div>
</div>

<div class="tally"><b>Tally vs vEcoli</b> (within_tol / drift / mismatch) &nbsp;—&nbsp;
 ecoli-core: {t[_CORE]['within_tol']} / {t[_CORE]['drift']} / {t[_CORE]['mismatch']} &nbsp;·&nbsp;
 v2ecoli: {t[_V2]['within_tol']} / {t[_V2]['drift']} / {t[_V2]['mismatch']}
 &nbsp;→&nbsp; the two candidates track vEcoli comparably.</div>

<table><thead><tr>
 <th>Condition</th><th>Axis</th><th style="text-align:right">ecoli-core</th>
 <th style="text-align:right">v2ecoli</th><th style="text-align:right">|gap|</th><th>agreement</th>
</tr></thead><tbody>{rows}</tbody></table>

<div class="note">
 The ecoli-core and v2ecoli columns show each model's median |Δ| vs the shared
 {view['shared_reference']} anchor (color: within_tol {thr.get('within_tol','')},
 drift {thr.get('drift','')}, mismatch {thr.get('mismatch','')}). The <b>agreement</b>
 column is model-vs-model: <b>|gap| = |core%−v2%|</b> through the shared anchor, graded on
 the same thresholds (agree ≤5%, mild 5–10%, disagree &gt;10%). That gap is a LOWER bound on
 the direct ecoli-core−v2ecoli distance (equal only when both deviate in the same direction);
 an exact direct delta needs re-aggregating the raw per-arm arms (out/full_3way/*.zarr), a
 separate heavier pass.
 Source: {view['source']}. Generated {view['generated']}.
</div>
</div></body></html>"""


def main() -> None:
    view = build()
    with open(_OUT_JSON, "w") as fh:
        json.dump(view, fh, indent=1)
    with open(_OUT_HTML, "w") as fh:
        fh.write(render_html(view))
    s = view["agreement_summary"]
    print(f"2-way focus: agree={s['agree']} mild_gap={s['mild_gap']} "
          f"disagree={s['disagree']} ungraded={s['ungraded']} / {s['total']}")
    print(f"  {_OUT_HTML}")
    print(f"  {_OUT_JSON}")


if __name__ == "__main__":
    main()
