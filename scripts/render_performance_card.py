#!/usr/bin/env python3
"""Render the `performance` study card from per-arm perf sidecars.

After an instrumented 3-engine run, each arm leaves a ``{id}_perf.json`` sidecar
(wall-clock + peak RSS per seed) next to its zarr stores. This reads the three
sidecars and writes the performance study's summary card — the one path that
turns the scaffolded placeholder into real numbers, without touching the main
phenotype assembler (the performance card reads sidecars, not run stores).

    python scripts/render_performance_card.py --out out/report/performance

When no sidecars are present the card renders an honest 'awaiting run' (never a
fabricated column).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent


def read_perf_sidecars(out_dir, model_ids) -> dict:
    """Map each model id to its perf record ({id}_perf.json) or None if absent."""
    out = Path(out_dir)
    result: dict = {}
    for mid in model_ids:
        p = out / f"{mid}_perf.json"
        result[mid] = json.loads(p.read_text(encoding="utf-8")) if p.exists() else None
    return result


def main(argv=None):
    import sys
    sys.path.insert(0, str(REPO))
    from scripts._compare.theme import MODEL_ORDER
    from scripts._compare.study_spec import STUDIES_ROOT
    from scripts._compare.report_cards import _sections_to_html
    from scripts._compare.report_cards.performance import build_performance_section
    from scripts._compare.viz_cards import write_report_cards

    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True,
                   help="run output dir holding the {id}_perf.json sidecars.")
    p.add_argument("--study", default="performance",
                   help="study name whose card to write (default: performance).")
    args = p.parse_args(argv)

    perf_by_model = read_perf_sidecars(args.out, MODEL_ORDER)
    sec = build_performance_section(perf_by_model)
    sec["nav_group"] = args.study
    sec["kind"] = "content"
    html = _sections_to_html([sec])
    ran = [m for m, r in perf_by_model.items() if (r or {}).get("seeds")]
    verdict = "ungraded"
    paths = write_report_cards(
        STUDIES_ROOT / args.study,
        [{"name": "summary", "html": html, "verdict": verdict, "axes": []}])
    print(f"[perf] arms with data: {ran or 'none'}")
    for pth in paths:
        print("wrote:", pth)


if __name__ == "__main__":
    main()
