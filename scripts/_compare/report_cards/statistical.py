"""`statistical` card — graded equivalence (violin/strip). as_step Step."""
from __future__ import annotations

import html as _html

from process_bigraph.composite import as_step

from scripts._compare.report_cards import (
    CARD_INPUTS, CARD_OUTPUTS, REPORT_CARD_STEPS)
from scripts._compare.report_card_section import build_report_card
from scripts._compare.verdict import worst


def _one_candidate(name, per_obs, variant, cid):
    """Build ONE candidate's pairwise statistical card vs vEcoli."""
    from scripts.comparison_report_card import OBSERVABLES, CARD_KEY, EXTRA_AXES, TOL
    left, right = {}, {}
    for obs in OBSERVABLES:
        ck = CARD_KEY.get(obs, obs)
        left[ck] = [s["ve_mean"] for s in per_obs.get(obs, [])]
        right[ck] = [s["v2_mean"] for s in per_obs.get(obs, [])]
    vjson, html = build_report_card(left, right, extra_axes=EXTRA_AXES,
                                    model_ref=f"{cid} @ {name} variant {variant}", tol_rel=TOL)
    axes = [ax for g in (vjson.get("groups") or {}).values() for ax in (g.get("axes") or [])]
    return html, vjson.get("overall"), axes


def _statistical_html_axes(name, per_obs, variant, extra=None, primary_label="v2ecoli"):
    extra = extra or {}
    if not extra:
        return _one_candidate(name, per_obs, variant, "v2ecoli")
    # Multi-candidate: one pairwise sub-card per candidate (each vs the SAME
    # vEcoli reference — no 3-way grade), axes namespaced by candidate id.
    series = {primary_label: per_obs, **extra}
    htmls, all_axes, verdicts = [], [], []
    for cid, po in series.items():
        html, overall, axes = _one_candidate(name, po, variant, cid)
        htmls.append(f'<h4 style="margin:12px 0 4px">{_html.escape(str(cid))} '
                     f'vs vEcoli</h4>{html}')
        verdicts.append(overall or "ungraded")
        for ax in axes:
            ax = dict(ax)
            ax["id"] = f"{cid}.{ax.get('id', '')}"
            ax["label"] = f"{cid}: {ax.get('label', '')}"
            all_axes.append(ax)
    return "".join(htmls), worst(verdicts), all_axes


@as_step(inputs=CARD_INPUTS, outputs=CARD_OUTPUTS, name="statistical_report_card",
         aliases=["statistical"])
def update_statistical_report_card(state):
    html, verdict, axes = _statistical_html_axes(
        state["name"], state["observables"], state["variant"],
        extra=state.get("extra_candidates") or None,
        primary_label=state.get("candidate_label") or "v2ecoli")
    return {"card_html": html, "verdict": verdict or "ungraded", "axes": axes}


REPORT_CARD_STEPS["statistical_report_card"] = update_statistical_report_card
