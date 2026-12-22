"""stats_robustness_figure — per-model seed spread across the graded axes.

The statistical-robustness study asks whether the models are reproducible across
stochastic seeds. Its Tests tab already carries the statistical / distribution
cards; its Visualizations tab needed a figure that is unmistakably ABOUT
robustness rather than another value-vs-time trajectory. This builder reads the
same per-seed run stores the cards use (via ``build_per_obs``), takes each
model's final-generation endpoint per seed on every graded axis, and renders the
across-seed spread — coefficient of variation per model, with the per-seed
endpoints shown — so a reader sees at a glance which model is tightest across
seeds and how the candidates compare to the vEcoli reference's own seed spread.

No fabrication: a model/axis with no readable seed renders blank; the seed count
is stated, and with few seeds the CV is labelled a seed-to-seed spread, not a
distribution claim.
"""
from __future__ import annotations

import statistics as _st

# graded axes (label) in the study's declared order
_AXES = [
    ("cell_mass", "cell mass"),
    ("dry_mass", "dry mass"),
    ("protein_mass", "protein mass"),
    ("rna_mass", "RNA mass"),
    ("instantaneous_growth_rate", "growth rate"),
]

# (model key in per_obs, display, colour) — reference first
_MODELS = [
    ("ve", "vEcoli", "#7c3aed"),
    ("v2", "v2ecoli", "#2563eb"),
]


def _endpoints(traces) -> list[float]:
    """Final value of each seed's (t, v) trace, skipping empties."""
    out = []
    for tr in traces or []:
        try:
            _t, v = tr
            vals = list(v)
            if vals:
                out.append(float(vals[-1]))
        except Exception:
            continue
    return out


def _cv(vals: list[float]) -> float | None:
    if len(vals) < 2:
        return None
    m = _st.mean(vals)
    if not m:
        return None
    return 100.0 * _st.pstdev(vals) / abs(m)


def _cell(vals: list[float]) -> str:
    if not vals:
        return '<td style="padding:4px 8px;color:#cbd5e1;font-size:11px">—</td>'
    cv = _cv(vals)
    if cv is None:
        txt, bg, fg = "n=1", "#f1f5f9", "#64748b"
    else:
        # tight (<2%) green, moderate (<5%) amber, loose red
        if cv < 2.0:
            bg, fg = "#dcfce7", "#166534"
        elif cv < 5.0:
            bg, fg = "#fef9c3", "#854d0e"
        else:
            bg, fg = "#fee2e2", "#991b1b"
        txt = f"CV {cv:.1f}%"
    dots = " ".join(f"{v:.3g}" for v in vals)
    return (
        f'<td style="padding:4px 8px;text-align:center;background:{bg};'
        f'color:{fg};font-variant-numeric:tabular-nums">{txt}'
        f'<span style="font-size:9px;display:block;opacity:0.75">{dots}</span></td>'
    )


def build_stats_figure(state: dict) -> str | None:
    """Return an HTML fragment of per-model across-seed spread, or None if no
    per-seed endpoint is readable. ``state`` is the harness render state
    (v2_dir, ve_dir, seeds, extra_candidate_ids)."""
    from scripts._compare.report_cards.trajectory import build_per_obs

    per_obs = build_per_obs(state)
    extra_ids = list(state.get("extra_candidate_ids") or [])
    cand_label = state.get("candidate_label") or "v2ecoli"
    # model columns: reference, primary candidate, then each extra (e.g. viva)
    cols = [("ve", "vEcoli", "#7c3aed"),
            ("v2", cand_label, "#2563eb")]
    extra_colour = {"viva_ecoli_core": "#059669"}
    for m in extra_ids:
        disp = "viva" if m == "viva_ecoli_core" else m
        cols.append((("extra", m), disp, extra_colour.get(m, "#0891b2")))

    def _traces(obs_d, key):
        if key == "ve":
            return obs_d.get("ve")
        if key == "v2":
            return obs_d.get("v2")
        # ("extra", mid)
        for e in obs_d.get("extra") or []:
            if e.get("name") == key[1]:
                return e.get("traces")
        return None

    nseed = 0
    body = []
    for axis, lab in _AXES:
        obs_d = per_obs.get(axis)
        if not obs_d:
            continue
        cells = []
        any_data = False
        for key, _disp, _col in cols:
            ep = _endpoints(_traces(obs_d, key))
            nseed = max(nseed, len(ep))
            if ep:
                any_data = True
            cells.append(_cell(ep))
        if any_data:
            body.append(
                '<tr><td style="padding:4px 8px;white-space:nowrap;font-size:12px;'
                f'color:#0f172a">{lab}</td>' + "".join(cells) + "</tr>"
            )
    if not body:
        return None

    head = (
        '<tr style="color:#475569;font-size:11px">'
        '<th style="padding:4px 8px;text-align:left">graded axis</th>'
        + "".join(f'<th style="padding:4px 8px;text-align:center;color:{col}">'
                  f'{disp}</th>' for _k, disp, col in cols)
        + "</tr>"
    )
    spread_word = "seed-to-seed spread" if nseed < 4 else "across-seed distribution"
    return (
        '<div class="study-figure" data-kind="statistical-robustness">'
        '<div style="font-size:12px;color:#334155;margin-bottom:4px">'
        f'Across-seed spread of the final-generation endpoint for each model on '
        f'every graded axis — coefficient of variation (CV) over {nseed} seeds, '
        f'with the per-seed endpoint values beneath. Lower CV = more reproducible. '
        f'This is the {spread_word}; the formal equivalence grade is on the '
        f'Tests tab (statistical / distribution cards).</div>'
        '<table style="border-collapse:collapse;border:1px solid #e2e8f0;'
        'width:100%">' + head + "".join(body) + "</table>"
        '<div style="font-size:11px;margin-top:6px;color:#475569">'
        '<span style="background:#dcfce7;color:#166534;padding:1px 6px;'
        'border-radius:3px">CV &lt; 2%</span> '
        '<span style="background:#fef9c3;color:#854d0e;padding:1px 6px;'
        'border-radius:3px">2–5%</span> '
        '<span style="background:#fee2e2;color:#991b1b;padding:1px 6px;'
        'border-radius:3px">&gt; 5%</span> across seeds.</div>'
        f'<p style="color:#94a3b8;font-size:11px;margin:10px 0 0">Endpoints are '
        f'read from the same per-seed stores the statistical card grades. With '
        f'{nseed} seeds the CV is an indicative spread, not a calibrated '
        f'distribution — read it alongside the Tests-tab equivalence grade.</p>'
        '</div>'
    )
