"""`standard` card — matched-time runs + per-observable evaluation. as_step Step;
the harness invokes it via core.link_registry['standard_report_card']."""
from __future__ import annotations

from process_bigraph.composite import as_step

from scripts._compare.report_cards import (
    CARD_INPUTS, CARD_OUTPUTS, _sections_to_html, REPORT_CARD_STEPS)
from scripts._compare.verdict import worst


def _standard_sections_and_axes(name, per_obs, plot_trajs, v2_bounds,
                                extra=None, primary_label="v2ecoli"):
    from scripts.comparison_report_card import runs_section, eval_section
    runs = runs_section(name, per_obs, plot_trajs, v2_bounds)
    ev = eval_section(name, per_obs, extra=extra, primary_label=primary_label)
    axes = []
    if extra:
        # One axis PER CANDIDATE per observable — each candidate graded pairwise
        # vs vEcoli (axis id namespaced by candidate so no 3-way grade is implied).
        cand_ids = ev.get("candidate_ids") or [primary_label]
        for row in ev.get("rows", []):
            for cid, cell in zip(cand_ids, row.get("cells") or []):
                v = cell.get("verdict", "ungraded")
                if v == "not_compared":
                    v = "ungraded"
                axes.append({"id": f"standard.{cid}.{row.get('label', '')}",
                             "label": f"{cid}: {row.get('label', '')}",
                             "verdict": v, "value": cell.get("median_rel"),
                             "meter": cell.get("reason", ""),
                             "detail": {"median_rel": cell.get("median_rel"),
                                        "max_rel": cell.get("max_rel")}})
    else:
        for row in ev.get("rows", []):
            v = row.get("verdict", "ungraded")
            if v == "not_compared":
                v = "ungraded"
            axes.append({"id": f"standard.{row.get('label', '')}", "label": row.get("label", ""),
                         "verdict": v, "value": row.get("median_rel"),
                         "meter": row.get("reason", ""),
                         "detail": {"median_rel": row.get("median_rel"),
                                    "max_rel": row.get("max_rel")}})
    return [runs, ev], axes


@as_step(inputs=CARD_INPUTS, outputs=CARD_OUTPUTS, name="standard_report_card",
         aliases=["standard"])
def update_standard_report_card(state):
    sections, axes = _standard_sections_and_axes(
        state["name"], state["observables"], state["plot_trajs"], state["v2_bounds"],
        extra=state.get("extra_candidates") or None,
        primary_label=state.get("candidate_label") or "v2ecoli")
    return {"card_html": _sections_to_html(sections),
            "verdict": worst(a["verdict"] for a in axes), "axes": axes}


REPORT_CARD_STEPS["standard_report_card"] = update_standard_report_card
