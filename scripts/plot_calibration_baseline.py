#!/usr/bin/env python3
"""THE calibration reference: what the baseline models do, before any DnaA mechanism is added.

Three arms, 3 seeds x 21 generations each, all mass-gated, all glucose minimal:
  vEcoli           CovertLab master 7536d847 (upstream) -- no DnaA code at all
  v2ecoli WITH     main 9d146009, fresh ParCa cache, 40 equilibrium reactions
                   (includes DNAA-INTRINSIC-HYDROLYSIS-RXN, merged by accident in c44e0132)
  v2ecoli PRE-DnaA same, with the hydrolysis row and the DnaA-ADP rate row removed (39 reactions)

All three declare nutrient_to_doubling_time['minimal'] = 44.0.

SELF-CONTAINED. Reads the vendored per-generation series committed with this investigation --
no reference to any run directory outside this repository. The 189 rows it needs were extracted
from 127 MB of distilled per-tick parquet by scripts/extract_calibration_series.py; regenerating
the dataset needs those runs, but redrawing the figure does not.

    .venv/bin/python scripts/plot_calibration_baseline.py
"""
from __future__ import annotations
import os, json, collections
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from scipy import stats

LO, HI = 44.0, 60.1
MUTE, MONO = "#555555", "DejaVu Sans Mono"
COL = {"upstream": ["#1d4ed8", "#0ea5e9", "#1e3a8a"],
       "with":     ["#c2410c", "#ea7317", "#7c2d12"],
       "pre":      ["#15803d", "#4ade80", "#14532d"]}

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INV = os.path.join(HERE, "workspace", "investigations", "whole-cell-model-comparison")
DATA = os.path.join(INV, "inputs", "datasets", "calibration_series.json")
CHARTS = os.path.join(HERE, "workspace", "studies",
                      "vecoli-cmp-01-calibration-baseline", "charts")

# ONE SOURCE ONLY. tau and the oriC paths both come from each run's distilled per-tick series,
# on all three arms, as recorded in the vendored dataset. Taking v2ecoli's tau from the runner
# LOGS instead (the division timestamp) while vEcoli's came from the distilled series inflated
# the gap by ~0.5 min and moved p from 0.047 to 0.037 -- caught in verification on 2026-11-01.
_D = json.load(open(DATA))
ARMS = {k: [({int(g): r["tau_min"] for g, r in a["per_generation"].items()},
             {int(g): r["path"] for g, r in a["per_generation"].items()})
            for a in _D["arms"][k]]
        for k in ("upstream", "with", "pre")}
LABEL = {"upstream": "vEcoli (no DnaA)",
         "with": "v2ecoli main, WITH hydrolysis",
         "pre": "v2ecoli main, hydrolysis REMOVED"}
w = lambda t, lo, hi: np.array([t[g] for g in range(lo, hi + 1) if g in t])

fig = plt.figure(figsize=(8.27, 14.6))
gs = fig.add_gridspec(4, 2, height_ratios=[1.05, 0.78, 0.80, 0.62], width_ratios=[1.6, 1.0],
                      hspace=0.58, wspace=0.30, left=0.10, right=0.90, top=0.945, bottom=0.455)

# A -- tau trajectories, 9 lineages
ax = fig.add_subplot(gs[0, :])
ax.axhspan(LO, HI, color="#dcfce7", zorder=0)
ax.axhline(LO, color="#16a34a", lw=1.3, ls="--", zorder=2)
ax.axhline(HI, color="#b91c1c", lw=1.3, ls="--", zorder=2)
ax.text(0.988, LO, "44.0 declared by ALL THREE ", fontsize=7.4, color="#16a34a",
        va="top", ha="right", transform=ax.get_yaxis_transform())
ax.text(0.012, HI, " 60.1  C + D", fontsize=7.4, color="#b91c1c",
        va="bottom", ha="left", transform=ax.get_yaxis_transform())
for key in ("upstream", "with", "pre"):
    for i, (t, _) in enumerate(ARMS[key]):
        g = sorted(t)
        ax.plot(g, [t[x] for x in g], "-", color=COL[key][i], lw=1.35, zorder=4,
                label=LABEL[key] if i == 0 else None)
ax.set_xlabel("generation"); ax.set_ylabel("doubling time $\\tau$  (min)")
ax.set_xlim(0.3, 21.7); ax.set_ylim(36, 84); ax.set_xticks(range(2, 22, 2))
ax.legend(frameon=False, fontsize=8.0, loc="upper left", ncol=3, columnspacing=1.2)
ax.set_title("9 lineages — 3 arms × 3 seeds × 21 generations, all mass-gated",
             fontsize=9.0, color=MUTE, pad=6)

# A2 -- oriC across generations, all 9 lineages
axo = fig.add_subplot(gs[2, :])
axo.axhspan(1.6, 4.4, color="#f0f9ff", zorder=0)
for y in (1, 2, 4):
    axo.axhline(y, color="#cbd5e1", lw=0.8, zorder=1)
OFF = {"upstream": -0.26, "with": 0.0, "pre": 0.26}
MK = {"upstream": "s", "with": "o", "pre": "^"}
for key in ("upstream", "with", "pre"):
    for i, (_, pth) in enumerate(ARMS[key]):
        for g, pat in pth.items():
            v = [int(x) for x in pat.split("->")]
            x = g + OFF[key] + (i - 1) * 0.075
            axo.plot([x, x], [v[0], max(v)], "-", color=COL[key][i], lw=0.9, alpha=0.6, zorder=3)
            axo.plot(x, v[0], MK[key], color=COL[key][i], ms=3.4, zorder=5)
            if max(v) != v[0]:
                axo.plot(x, max(v), MK[key], mfc="white", mec=COL[key][i], mew=0.9, ms=3.4, zorder=5)
axo.set_yticks([1, 2, 4]); axo.set_ylim(0.5, 4.8)
axo.set_ylabel("oriC copies per cell"); axo.set_xlabel("generation")
axo.set_xlim(0.3, 21.7); axo.set_xticks(range(2, 22, 2))
axo.set_title("oriC ACROSS GENERATIONS — filled = at birth, open = maximum reached.  "
              "squares vEcoli, circles v2ecoli WITH, triangles v2ecoli PRE.\n"
              "a drop to 1 is a cell whose parent skipped initiation; those cells are forced over C+D",
              fontsize=8.2, color=MUTE, pad=6)

# B -- tau spread per arm, gens 4-21
axb = fig.add_subplot(gs[1, 0])
rng = np.random.default_rng(0)
for k, key in enumerate(("upstream", "with", "pre")):
    v = np.concatenate([w(t, 4, 21) for t, _ in ARMS[key]])
    axb.boxplot([v], positions=[k], widths=0.56, showfliers=False,
                medianprops=dict(color=COL[key][0], lw=2.0),
                boxprops=dict(color=COL[key][0], lw=1.3),
                whiskerprops=dict(color=COL[key][0], lw=1.0),
                capprops=dict(color=COL[key][0], lw=1.0))
    axb.plot(rng.normal(k, 0.065, len(v)), v, "o", color=COL[key][0], ms=2.7, alpha=0.45, zorder=3)
    for i, (t, _) in enumerate(ARMS[key]):
        axb.plot(k, w(t, 4, 21).mean(), "D", color="black", ms=4.6, zorder=6)
axb.axhline(HI, color="#b91c1c", lw=1.0, ls="--"); axb.axhline(LO, color="#16a34a", lw=1.0, ls="--")
axb.set_xticks([0, 1, 2]); axb.set_xticklabels(["vEcoli", "v2ecoli\nWITH", "v2ecoli\nPRE-DnaA"], fontsize=8)
axb.set_ylabel("$\\tau$  (min),  gens 4-21"); axb.set_xlim(-0.6, 2.6)
axb.set_title("spread (diamonds = seed means)", fontsize=8.4, color=MUTE, pad=5)

# C -- % of generations over C+D
axc = fig.add_subplot(gs[1, 1])
for k, key in enumerate(("upstream", "with", "pre")):
    v = np.concatenate([w(t, 4, 21) for t, _ in ARMS[key]])
    pct = 100 * (v >= HI).mean()
    axc.bar(k, pct, color=COL[key][0], width=0.62)
    axc.text(k, pct + 1.5, f"{pct:.0f}", ha="center", fontsize=8.4, color=COL[key][0])
axc.set_xticks([0, 1, 2]); axc.set_xticklabels(["vEcoli", "WITH", "PRE"], fontsize=8.0)
axc.set_ylabel("% of generations\nat or above C+D", fontsize=8.4); axc.set_ylim(0, 50)
axc.set_title("cells that cannot finish", fontsize=8.4, color=MUTE, pad=5)

# D -- oriC path composition
axd = fig.add_subplot(gs[3, :])
ORDER = [("2->4", "#16a34a", "born 2 $\\to$ 4   CLEAN"),
         ("2", "#f59e0b", "stays 2   SKIPPED"),
         ("1->2->4", "#60a5fa", "born 1 $\\to$ 2 $\\to$ 4   catch-up"),
         ("1->2", "#b91c1c", "born 1 $\\to$ 2   a cycle behind")]
for k, key in enumerate(("upstream", "with", "pre")):
    c = collections.Counter(p for _, pth in ARMS[key] for p in pth.values())
    n = sum(c.values()); left = 0
    for pat, col, lab in ORDER:
        v = 100 * c.get(pat, 0) / n
        axd.barh(k, v, left=left, color=col, height=0.55, label=lab if k == 0 else None)
        if v > 5:
            axd.text(left + v / 2, k, f"{v:.0f}%", ha="center", va="center",
                     fontsize=8, color="white", weight="bold")
        left += v
axd.set_yticks([0, 1, 2])
axd.set_yticklabels(["vEcoli", "v2ecoli WITH", "v2ecoli PRE"], fontsize=8.6)
axd.set_xlim(0, 100); axd.set_ylim(2.6, -0.6); axd.set_xlabel("% of generations   (oriC copies per cell at birth and at division, "
               "63 generations per arm)", fontsize=8.6)
axd.legend(frameon=False, fontsize=7.6, ncol=4, loc="lower center",
           bbox_to_anchor=(0.5, 1.02), handlelength=1.3, columnspacing=1.4)


# caption
st = {}
for key in ("upstream", "with", "pre"):
    st[key] = ([w(t, 4, 21).mean() for t, _ in ARMS[key]],
               np.concatenate([w(t, 4, 21) for t, _ in ARMS[key]]))
pu = {k: stats.ttest_ind(st["upstream"][0], st[k][0]).pvalue for k in ("with", "pre")}
pwp = stats.ttest_ind(st["with"][0], st["pre"][0]).pvalue
# number of v2ecoli generations the born-at-2 / born-at-1 tau separation is asserted over.
# Was hard-coded 147 in the pre-vendoring script; that matched no generation set (the real
# count is 126, and the separation in fact holds across all 189 generations of all 3 arms).
NV2 = sum(len(pth) for k in ("with", "pre") for _, pth in ARMS[k])
cl = {k: 100 * collections.Counter(p for _, pth in ARMS[k] for p in pth.values()).get("2->4", 0)
      / sum(len(pth) for _, pth in ARMS[k]) for k in ARMS}
fig.text(0.10, 0.418, (
 f"  arm                              tau (gens 4-21)   seed means          vs 44.0   clean oriC\n"
 f"  vEcoli  (no DnaA at all)         {st['upstream'][1].mean():5.1f} +/-{st['upstream'][1].std(ddof=1):4.1f}      "
 f"{', '.join(f'{x:.1f}' for x in st['upstream'][0])}   {100*(st['upstream'][1].mean()-LO)/LO:+5.0f} %     {cl['upstream']:3.0f} %\n"
 f"  v2ecoli WITH hydrolysis          {st['with'][1].mean():5.1f} +/-{st['with'][1].std(ddof=1):4.1f}      "
 f"{', '.join(f'{x:.1f}' for x in st['with'][0])}   {100*(st['with'][1].mean()-LO)/LO:+5.0f} %     {cl['with']:3.0f} %\n"
 f"  v2ecoli hydrolysis REMOVED       {st['pre'][1].mean():5.1f} +/-{st['pre'][1].std(ddof=1):4.1f}      "
 f"{', '.join(f'{x:.1f}' for x in st['pre'][0])}   {100*(st['pre'][1].mean()-LO)/LO:+5.0f} %     {cl['pre']:3.0f} %\n\n"
 f"  seed-level t-tests (3 vs 3; the SEED is the experimental unit):\n"
 f"     vEcoli vs v2ecoli WITH        {st['with'][1].mean()-st['upstream'][1].mean():+5.1f} min   p = {pu['with']:.3f}\n"
 f"     vEcoli vs v2ecoli PRE-DnaA    {st['pre'][1].mean()-st['upstream'][1].mean():+5.1f} min   p = {pu['pre']:.3f}\n"
 f"     WITH vs PRE-DnaA              {st['pre'][1].mean()-st['with'][1].mean():+5.1f} min   p = {pwp:.3f}   (not significant)\n\n"
 f"1. THE DEFICIT IS INHERITED. All three declare 44.0 and none reaches it. vEcoli -- the\n"
 f"   upstream model, which contains no DnaA code at all -- already misses its target by 20 %.\n\n"
 f"2. v2ecoli ROUGHLY DOUBLES IT, and that is established: "
 f"{st['with'][1].mean()-st['upstream'][1].mean():+.1f} min, p = {pu['with']:.3f}.\n\n"
 f"3. IT IS NOT SENSITIVE TO HOW DnaA NUCLEOTIDE STATE IS HANDLED. A second v2ecoli\n"
 f"   configuration, with the accidentally-merged hydrolysis gone, overshoots vEcoli by the\n"
 f"   a similar margin ({st['pre'][1].mean()-st['upstream'][1].mean():+.1f} min, p = {pu['pre']:.3f}), and vEcoli sits below BOTH v2ecoli arms.\n"
 f"   CAVEAT: that arm is NOT 'WITH minus the hydrolysis'. It reverts the whole accidental\n"
 f"   merge by design, which also drops the DnaA+ADP rate row -- a row that did not exist\n"
 f"   before that merge. Without it, DnaA+ADP is solved to equilibrium each tick and pins\n"
 f"   DnaA-ATP at 99.85 %, so the WITH-vs-PRE null (p = {pwp:.3f}) is expected by construction\n"
 f"   and does NOT single out the hydrolysis.\n\n"
 f"4. THE COST IS CYCLING. Clean oriC 2->4 falls from {cl['upstream']:.0f} % in vEcoli to ~{cl['with']:.0f} % in v2ecoli.\n"
 f"   A generation that SKIPS initiation does so at NORMAL length (50-59 min); its daughters are\n"
 f"   then born at 1 oriC and FORCED over C+D. Across {NV2} v2ecoli generations the separation is\n"
 f"   exact: born at 2 => tau <= 60.0, born at 1 => tau >= 60.1.\n\n"
 f"ALL tau VALUES COME FROM THE DISTILLED PER-TICK SERIES ON ALL THREE ARMS (one source).\n\n"
 f"CALIBRATION TARGET 44-60 MIN. Judge a replacement initiation mechanism on KEEPING GENERATIONS\n"
 f"BORN AT 2 -- i.e. holding tau under C+D -- not on driving tau to 44. The open mechanism question\n"
 f"is why a 55-minute cell misses the mass-per-origin threshold, and it predates the DnaA work."),
 fontsize=7.0, color=MUTE, va="top", linespacing=1.44, family=MONO)

fig.suptitle("Calibration baseline: what the models do before any DnaA mechanism",
             fontsize=11.8, y=0.976)
os.makedirs(CHARTS, exist_ok=True)
with PdfPages(os.path.join(CHARTS, "00_calibration_baseline.pdf")) as pdf:
    pdf.savefig(fig)
fig.savefig(os.path.join(CHARTS, "00_calibration_baseline.png"), dpi=160)
plt.close(fig)
print("wrote", os.path.join(CHARTS, "00_calibration_baseline.{pdf,png}"))
