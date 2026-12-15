#!/usr/bin/env python3
"""Render one committed SVG per performance study from its evidence JSON.

Centralized (one renderer, all four studies) rather than a per-study script.
Okabe-Ito colorblind-safe palette, matplotlib SVG.

Usage:
    python render_study_charts.py <study-slug> --out <chart.svg>
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OI = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73",
      "vermilion": "#D55E00", "sky": "#56B4E9", "grey": "#999999"}

WS = Path(__file__).resolve().parents[4]          # worktree root
STUDIES = WS / "workspace" / "studies"


def _breakdown(ev, ax):
    split = ev["split_self_time_pct"]
    labels = ["compute", "framework", "emitter I/O"]
    vals = [split["compute"], split["framework"], split["emitter_io"]]
    colors = [OI["blue"], OI["grey"], OI["sky"]]
    ax.barh(labels, vals, color=colors)
    for i, v in enumerate(vals):
        ax.text(v + 1, i, f"{v:.1f}%", va="center", fontsize=10)
    ax.set_xlim(0, 100)
    ax.set_xlabel("% of warmed tick (self-time)")
    ax.set_title(f"perf-00: v2ecoli is compute-bound ({ev['ms_per_tick_wall']:.0f} ms/tick)")


def _scheduler(ev, ax):
    rows = sorted(ev["rows"], key=lambda r: r["P"])
    P = [r["P"] for r in rows]
    ax.plot(P, [r["scan_ms"] for r in rows], "o-", color=OI["vermilion"], label="scan O(P²) (before)")
    ax.plot(P, [r["heap_ms"] for r in rows], "o-", color=OI["green"], label="heap O(P log P) (after)")
    ax.set_yscale("log"); ax.set_xlabel("processes (distinct intervals)"); ax.set_ylabel("wall ms (horizon=20)")
    ax.set_title("perf-01: multi-rate scheduler (#270) — 9x→136x, grows with P")
    ax.legend()


def _binding(ev, ax):
    names = ["bulk-binding\n(tellurium update)", "FBA GLPK→HiGHS\n(steady state)", "FBA GLPK→HiGHS\n(cold start)"]
    vals = [ev["bulk_binding"]["speedup_x"], ev["fba_solver_swap"]["steady_state_speedup_x"],
            ev["fba_solver_swap"]["cold_start_speedup_x"]]
    colors = [OI["grey"], OI["grey"], OI["orange"]]
    ax.bar(names, vals, color=colors)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.1, f"{v:.1f}×", ha="center", fontsize=10)
    ax.axhline(1.0, color=OI["vermilion"], ls="--", lw=1, label="no speedup")
    ax.set_ylabel("speedup (×)")
    ax.set_title("perf-02: binding levers — regime-specific / cold-start only for v2ecoli")
    ax.legend()


def _intratick(ev, ax):
    ax.bar(["realized\n(as-wired)", "ceiling\n(2.55×)"], [ev["realized_x"], ev["ceiling_x"]],
           color=[OI["vermilion"], OI["green"]])
    for i, v in enumerate([ev["realized_x"], ev["ceiling_x"]]):
        ax.text(i, v + 0.05, f"{v:.2f}×", ha="center", fontsize=10)
    ax.set_ylabel("intra-tick speedup (×)")
    ax.set_title("perf-03: 2.55× ceiling, ~1.0× realized (cyclic step network serializes)")


RENDER = {
    "perf-00-runtime-breakdown": ("breakdown.json", _breakdown),
    "perf-01-scheduler-multirate": ("scheduler.json", _scheduler),
    "perf-02-simulator-binding": ("binding.json", _binding),
    "perf-03-intra-tick-parallelism": ("intratick.json", _intratick),
}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("slug")
    p.add_argument("--out", required=True)
    args = p.parse_args()
    ev_name, fn = RENDER[args.slug]
    ev = json.loads((STUDIES / args.slug / "evidence" / ev_name).read_text())
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    fn(ev, ax)
    fig.tight_layout()
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, format="svg", bbox_inches="tight")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
