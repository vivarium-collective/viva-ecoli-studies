"""Performance study: per-arm wall-clock & peak-RSS instrumentation + card.

The `performance` phenotype reads per-arm perf sidecars ({id}_perf.json) written
by run_comparison_ensemble, NOT biological run stores. These tests pin:
  * the peak-RSS helper (resource.getrusage, darwin/linux units),
  * the honest 3-column card — present models show real numbers, a missing arm
    shows 'awaiting run' with NO fabricated value,
  * the sidecar reader (present → record, absent → None).
"""
from __future__ import annotations

import json

from scripts.run_comparison_ensemble import _peak_rss_mb
from scripts._compare.report_cards.performance import build_performance_section
from scripts.render_performance_card import read_perf_sidecars


def _rec(wall_list, rss_list):
    return {"composite": "x", "condition": "basal", "n_seeds": len(wall_list),
            "wall_s": sum(wall_list),
            "seeds": [{"seed": i, "wall_seconds": w, "peak_rss_mb": r}
                      for i, (w, r) in enumerate(zip(wall_list, rss_list))]}


def test_peak_rss_mb_positive():
    v = _peak_rss_mb()
    assert isinstance(v, float) and v > 0


def test_performance_card_shows_numbers_and_awaiting():
    perf = {"vecoli": _rec([10.0, 12.0], [2000.0, 2200.0]),
            "v2ecoli": _rec([20.0, 24.0], [4000.0, 4400.0]),
            "viva_ecoli_core": None}
    sec = build_performance_section(perf)
    html = sec["html"]
    # present models' median wall-clock and peak RSS appear
    assert "11.0 s" in html      # vecoli median of 10,12
    assert "22.0 s" in html      # v2ecoli median of 20,24
    assert "2200 MB" in html     # vecoli peak (max)
    assert "4400 MB" in html     # v2ecoli peak (max)
    # the missing arm is honest — awaiting run, and carries NO fabricated number
    assert "awaiting run" in html.lower()
    assert html.count("MB") == 2  # only the two present models, never the viva arm


def test_read_perf_sidecars(tmp_path):
    (tmp_path / "vecoli_perf.json").write_text(json.dumps(_rec([1.0], [100.0])))
    (tmp_path / "v2ecoli_perf.json").write_text(json.dumps(_rec([2.0], [200.0])))
    got = read_perf_sidecars(str(tmp_path),
                             ["vecoli", "v2ecoli", "viva_ecoli_core"])
    assert got["vecoli"]["seeds"][0]["wall_seconds"] == 1.0
    assert got["v2ecoli"]["seeds"][0]["peak_rss_mb"] == 200.0
    assert got["viva_ecoli_core"] is None
