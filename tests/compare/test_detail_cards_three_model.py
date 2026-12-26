"""Final-review fix #1A: the detail cards (composition/metabolism/trajectory/
distribution) must render ALL declared models, not a silent 2-engine view.

Two levels, both hermetic (no zarr, no sims):
  * the shared viz primitives render an EXTRA model series when given one;
  * each card's data collector reads `state["extra_candidate_ids"]` prefixes,
    via a monkeypatched `read_pbg_local`, so the third model reaches the figure.
"""
from __future__ import annotations

import numpy as np

from scripts._compare.plotly_helpers import (
    grouped_bar_html, overlay_html, violin_html)


# ---- primitives render a 3rd series when asked ----------------------------- #
def test_grouped_bar_renders_extra_series():
    html = grouped_bar_html(
        ["protein", "rna"], [0.5, 0.2], [0.48, 0.21],
        extra=[("viva_ecoli_core", [0.49, 0.19], "#2563eb")], first=True)
    assert "viva_ecoli_core" in html
    assert "#2563eb" in html


def test_overlay_renders_extra_series():
    per_obs = {"cell_mass": {
        "v2": [(np.array([0.0, 1.0]), np.array([1.0, 2.0]))],
        "ve": [(np.array([0.0, 1.0]), np.array([1.0, 2.1]))],
        "gen_bounds": [],
        "extra": [{"name": "viva_ecoli_core",
                   "traces": [(np.array([0.0, 1.0]), np.array([1.0, 1.9]))],
                   "color": "#2563eb"}]}}
    html = overlay_html(per_obs, title="t")
    assert "viva_ecoli_core" in html


def test_violin_renders_extra_series():
    recs = [{"label": "cell_mass", "v2_values": [1.0, 1.1], "ve_values": [1.0, 1.2],
             "meter": "", "extra": [{"name": "viva_ecoli_core",
                                     "values": [0.9, 1.05], "color": "#2563eb"}]}]
    html = violin_html(recs, title="t")
    assert "viva_ecoli_core" in html


# ---- cards collect the extra model from its own zarr prefix ---------------- #
def _fake_reader(by_prefix):
    """A read_pbg_local stand-in: path .../<prefix>_seed00.zarr -> canned dict."""
    def _read(path, observables):
        for prefix, data in by_prefix.items():
            if f"/{prefix}_seed" in path or path.endswith(f"{prefix}_seed00.zarr"):
                return data
        return {}
    return _read


def _series(val):
    t = np.array([0.0, 1.0, 2.0])
    return (t, np.array([val, val, val]))


def _state():
    return {"name": "s", "condition": "basal", "seeds": 1,
            "v2_dir": "/out/basal", "ve_dir": "/out/basal",
            "candidate_label": "v2ecoli",
            "extra_candidate_ids": ["viva_ecoli_core"]}


def test_composition_collect_includes_extra(monkeypatch):
    import scripts._compare.report_cards.composition as comp
    canned = {
        "v2ecoli": {"dry_mass": _series(1.0), "protein_mass": _series(0.5),
                    "rna_mass": _series(0.2), "cell_mass": _series(1.2)},
        "vecoli": {"dry_mass": _series(1.0), "protein_mass": _series(0.5),
                   "rna_mass": _series(0.2), "cell_mass": _series(1.2)},
        "viva_ecoli_core": {"dry_mass": _series(1.0), "protein_mass": _series(0.45),
                            "rna_mass": _series(0.22), "cell_mass": _series(1.1)}}
    monkeypatch.setattr(comp.os.path, "isdir", lambda p: True)
    monkeypatch.setattr(comp, "read_pbg_local", _fake_reader(canned))
    per_obs = comp._collect(_state())
    assert "viva_ecoli_core" in per_obs["dry_mass"]["extra"]
    assert per_obs["protein_mass"]["extra"]["viva_ecoli_core"]


def test_metabolism_collect_includes_extra(monkeypatch):
    import scripts._compare.report_cards.metabolism as met
    canned = {p: {"instantaneous_growth_rate": _series(0.01),
                  "cell_mass": _series(1.0), "dry_mass": _series(0.9)}
              for p in ("v2ecoli", "vecoli", "viva_ecoli_core")}
    monkeypatch.setattr(met.os.path, "isdir", lambda p: True)
    monkeypatch.setattr(met, "read_pbg_local", _fake_reader(canned))
    per_obs = met._collect(_state())
    assert "viva_ecoli_core" in per_obs["cell_mass"]["extra"]


def test_trajectory_build_per_obs_includes_extra(monkeypatch):
    import scripts._compare.report_cards.trajectory as traj
    canned = {p: {"cell_mass": _series(1.0), "dry_mass": _series(0.9)}
              for p in ("v2ecoli", "vecoli", "viva_ecoli_core")}
    monkeypatch.setattr(traj.os.path, "isdir", lambda p: True)
    monkeypatch.setattr(traj, "read_pbg_local", _fake_reader(canned))
    per_obs = traj.build_per_obs(_state())
    assert any(e["name"] == "viva_ecoli_core"
               for e in per_obs["cell_mass"].get("extra", []))


def test_distribution_pooled_includes_extra(monkeypatch):
    import scripts._compare.report_cards.distribution as dist
    canned = {p: {"cell_mass": _series(1.0)}
              for p in ("v2ecoli", "vecoli", "viva_ecoli_core")}
    monkeypatch.setattr(dist.os.path, "isdir", lambda p: True)
    monkeypatch.setattr(dist, "read_pbg_local", _fake_reader(canned))
    pooled = dist.pooled_per_cell(_state())
    assert "viva_ecoli_core" in pooled["cell_mass"]["extra"]
