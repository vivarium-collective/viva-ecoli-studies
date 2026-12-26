"""Registry of modular comparison report cards (as_step Steps).

Cards are process-bigraph Steps registered in REPORT_CARD_STEPS and
accessible via core.link_registry['<name>_report_card']. Each card's
update function returns {card_html, verdict, axes}.
"""
from __future__ import annotations

import html as _html

Section = dict  # {title, kind, html, anchor, verdict?}

# Typed contract for a report-card Step. Pragmatic: structural fields typed;
# the per-seed stat records under `observables` stay loose. Strings pinned in
# Task 1 Step 1 — substitute the validated forms if any printed BAD.
CARD_INPUTS = {
    "name": "string", "condition": "string",
    "seeds": "integer", "generations": "integer", "variant": "integer",
    "observables": "tree[list[map]]", "plot_trajs": "tree[map]",
    "v2_bounds": "list[float]", "config": "tree[map]",
    "v2_dir": "string", "ve_dir": "string",
    "observable_bulk_ids": "list[string]",
    # Analysis-time generation window: cards grade only generations >= this.
    # Declared as a port for the same reason `observable_bulk_ids` is — an
    # undeclared key reaching a card works only because the assembler calls
    # `step.update(state)` directly, which is a property of one caller rather
    # than of the card contract.
    "generation_lower_bound": "integer",
    # Extra candidate series for the unified N-column render: {candidate_id:
    # per_obs} for every NON-primary candidate (empty → the classic 2-column
    # card). `candidate_label` is the PRIMARY candidate id (the `state["observables"]`
    # series), default "v2ecoli". Both reach the card only via the assembler's
    # direct `step.update(state)` — same mechanism as the keys above.
    "extra_candidates": "tree[map]",
    "candidate_label": "string",
}
CARD_OUTPUTS = {
    "card_html": "overwrite[string]",
    "verdict": "overwrite[string]",
    "axes": "overwrite[list[map]]",
}

REPORT_CARD_STEPS: dict[str, type] = {}   # {name: StepCls}; populated by the card modules


def _row_table(rows: list) -> str:
    cells = []
    for r in rows:
        label = _html.escape(str(r.get("label", "")))
        left = _html.escape(str(r.get("left", "")))
        right = _html.escape(str(r.get("right", "")))
        verdict = _html.escape(str(r.get("verdict", "")))
        reason = _html.escape(str(r.get("reason", "")))
        cells.append(
            f'<tr><td style="padding:2px 10px">{label}</td>'
            f'<td style="padding:2px 10px">{left}</td>'
            f'<td style="padding:2px 10px">{right}</td>'
            f'<td style="padding:2px 10px">{verdict}</td>'
            f'<td style="padding:2px 10px;color:#6b7280">{reason}</td></tr>')
    return ('<table style="border-collapse:collapse;font-size:13px">'
            '<thead><tr style="text-align:left">'
            '<th style="padding:2px 10px">observable</th><th>vEcoli</th>'
            '<th>v2ecoli</th><th>verdict</th><th>note</th></tr></thead><tbody>'
            + "".join(cells) + "</tbody></table>")


def _grade_chip(verdict: str) -> str:
    """A small glyph+verdict chip, colored by status (never color-alone)."""
    from scripts._compare.theme import STATUS
    e = STATUS.get(verdict, {"color": "#6b7280", "glyph": "·", "label": "ungraded"})
    return (f'<span style="color:{e["color"]};font-weight:600" '
            f'title="{_html.escape(str(e["label"]))} ({_html.escape(str(verdict))})">'
            f'{e["glyph"]}</span>')


def _row_table_multi(rows: list, candidate_ids: list) -> str:
    """Unified N-candidate table: observable | vEcoli(reference) | one column per
    candidate (value + rel-Δ-vs-vEcoli + per-candidate verdict chip) | note.

    Each candidate is graded PAIRWISE against the SAME vEcoli reference — there is
    no 3-way grade. A row carries `cells`: an ordered list (one per candidate_id)
    of `{value, rel, verdict, reason}`; a row WITHOUT `cells` renders as a spanning
    label divider (the per-condition `── cond ──` separators parca emits).
    """
    from scripts._compare.theme import MODEL_COLORS
    _MUTED = "#6b7280"

    def _swatch(model_id: str) -> str:
        color = MODEL_COLORS.get(model_id, _MUTED)
        return (f'<span style="display:inline-block;width:8px;height:8px;'
                f'border-radius:2px;background:{color};margin-right:5px"></span>')

    ncol = len(candidate_ids)
    head = ('<tr style="text-align:left"><th style="padding:2px 10px">observable</th>'
            f'<th style="padding:2px 10px">{_swatch("vecoli")}vEcoli (ref)</th>'
            + "".join(f'<th style="padding:2px 10px">{_swatch(str(c))}'
                      f'{_html.escape(str(c))}</th>'
                      for c in candidate_ids)
            + '<th style="padding:2px 10px">note</th></tr>')
    body = []
    for r in rows:
        label = _html.escape(str(r.get("label", "")))
        cells = r.get("cells")
        if not cells:
            # divider / label-only row: span the whole width.
            body.append(
                f'<tr><td colspan="{ncol + 3}" style="padding:4px 10px;'
                f'font-weight:600;color:#374151">{label}</td></tr>')
            continue
        ve = _html.escape(str(r.get("ve", r.get("left", "—"))))
        tds = [f'<td style="padding:2px 10px">{label}</td>',
               f'<td style="padding:2px 10px">{ve}</td>']
        for c in cells:
            val = _html.escape(str(c.get("value", "—")))
            rel = _html.escape(str(c.get("rel", "")))
            chip = _grade_chip(c.get("verdict", "ungraded"))
            tds.append(
                f'<td style="padding:2px 10px">{val} '
                f'<span style="color:#6b7280">{rel}</span> {chip}</td>')
        reason = _html.escape(str((cells[0] or {}).get("reason", "") if cells else ""))
        tds.append(f'<td style="padding:2px 10px;color:#6b7280">{reason}</td>')
        body.append(f'<tr>{"".join(tds)}</tr>')
    return ('<table style="border-collapse:collapse;font-size:13px">'
            f'<thead>{head}</thead><tbody>{"".join(body)}</tbody></table>')


def _sections_to_html(sections: list) -> str:
    """Render a card's section dicts into one HTML fragment. A section with an
    `html` field is emitted as-is; a section with `rows` is rendered as a table
    (eval_section / parca_section produce rows). When a section declares
    `candidate_ids` with more than one candidate, the unified N-column renderer
    is used; otherwise the classic 2-column (vEcoli vs v2ecoli) table — so a
    single-candidate card is byte-for-byte what it always was."""
    parts = []
    for sec in sections:
        if sec.get("title"):
            parts.append(f'<h3 style="margin:14px 0 6px">{_html.escape(str(sec["title"]))}</h3>')
        if sec.get("desc"):
            parts.append(f'<p style="color:#6b7280;font-size:12px">{_html.escape(str(sec["desc"]))}</p>')
        if sec.get("html"):
            parts.append(sec["html"])
        elif sec.get("rows"):
            cand_ids = sec.get("candidate_ids") or []
            if len(cand_ids) > 1:
                parts.append(_row_table_multi(sec["rows"], cand_ids))
            else:
                parts.append(_row_table(sec["rows"]))
    return "".join(parts)


# Built-in card modules register themselves into REPORT_CARD_STEPS on import.
from scripts._compare.report_cards import standard, statistical  # noqa: E402,F401
from scripts._compare.report_cards import parca, config_diff, config  # noqa: E402,F401
from scripts._compare.report_cards import trajectory, distribution  # noqa: E402,F401
from scripts._compare.report_cards import metabolism, composition  # noqa: E402,F401
from scripts._compare.report_cards import bulk_kpi  # noqa: E402,F401
from scripts._compare.report_cards import summary  # noqa: E402,F401
