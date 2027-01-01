# viva-ecoli-studies

Investigations and analyses for
**[`viva-ecoli-core`](https://github.com/vivarium-collective/viva-ecoli-core)**,
the whole-cell *E. coli* simulator engine built on process-bigraph (partitioned
architecture).

**This repository is the research — not the simulation code.** It holds the
investigations, studies, their results, figures, visualizations, references, and
run provenance. The simulator itself — the `viva_ecoli_core` Python package (core
simulation modules + composites), its ParCa reconstruction, and the model blobs —
lives in the companion repository
**[`vivarium-collective/viva-ecoli-core`](https://github.com/vivarium-collective/viva-ecoli-core)**
and is pinned here as the optional `engine` extra.

The two repositories are the two halves of one project and point at each other:
the engine is *how* the cell is simulated; this repo is *what we asked* and *what
we found*, published as a browsable, no-server dashboard:

### → **https://viva-ecoli-studies.vivaworkbench.org**

## The dependency boundary

The division of responsibility is deliberately narrow:

- **This repo owns everything about the investigations and analyses** — every
  `study.yaml` / `investigation.yaml`, the committed figures and visualizations
  (`reports/figures/`, each study's `viz/`), the chart- and analysis-generating
  scripts (`workspace/studies/*/sims/`, `workspace/investigations/*/analysis/`),
  references, and the frozen dashboard snapshot. None of this needs the engine to
  *read* — the published dashboard renders entirely from committed assets.
- **It needs only the core simulation modules + composites from `viva-ecoli-core`.**
  The runner/analysis scripts import solely the engine's simulation surface —
  `viva_ecoli_core.composites.*`, `viva_ecoli_core.core`, `viva_ecoli_core.colony`,
  `viva_ecoli_core.colony_bench`, `viva_ecoli_core.bridge`, `viva_ecoli_core.types`,
  `viva_ecoli_core.processes.*`. They do **not** import the engine's
  visualization/analysis/report helpers; the visualizations the studies display are
  committed assets or are generated inline (matplotlib/plotly) by the scripts in
  this repo. (The engine's `viva_ecoli_core/visualizations/` Step classes that
  remain there are referenced by the *composites*, so they stay with the composites
  in the engine by design; moving them here would make the engine depend on this
  repo.)

## What's public, and what reproducing requires

The **results are public**: every investigation and study — its question,
design, findings, verdicts, acceptance tests, and committed figures — is in this
repository and browsable without the engine.

**The engine is now public too.** Re-running or reproducing a study means
installing
[`viva-ecoli-core`](https://github.com/vivarium-collective/viva-ecoli-core) (the
`engine` extra) and executing the composites — you can now read and install the
engine directly, no special access required. (The engine pulls a few of its own
upstream pins from the [vivarium-collective](https://github.com/vivarium-collective)
ecosystem; see its `pyproject.toml`.)

## Layout

```
workspace.yaml                 # workspace manifest (layout, runtime, imports, registry)
workspace/
  investigations/              # investigations (colonies, dnaa-replication, pdmp, …)
  studies/                     # studies (study.yaml + viz/ + sims/ + charts/)
  references/                  # papers, expert docs
  experiments/
reports/figures/               # figures referenced by studies via file:reports/figures/...
scripts/                       # study runner scripts (engine-coupled; need the engine extra)
```

Studies cite composites by the engine's dotted paths
(`viva_ecoli_core.composites.*`, plus imported packages such as `pbg_copasi.*`
and `viva_munk.*`). The imported packages and their git pins are declared in
`workspace.yaml` and `pyproject.toml`.

## Install

Two modes, because the dashboard is engine-free but re-running is not:

```bash
# Browse + re-publish the read-only dashboard (no engine needed).
# The dashboard is published from a frozen snapshot (reports/frozen/), so this
# path never imports the engine.
uv sync

# Re-run / reproduce a study (installs the viva-ecoli-core engine).
uv sync --extra engine
```

`viva-ecoli-core` is declared as the optional `engine` extra so the public
publish path stays light and never has to build the engine. The `pyproject.toml`
replicates the engine's `[tool.uv.sources]` git pins (git pins do not propagate
transitively through a git dependency) and pins `viva-ecoli-core` itself to
`main`.

## Published dashboard

A read-only, no-server snapshot of every investigation and study is published to
**https://viva-ecoli-studies.vivaworkbench.org** (hub mode) by
`.github/workflows/publish-dashboard.yml`, built from the committed
`reports/frozen/` snapshot. Re-freeze the snapshot (on a host with the engine
installed) after bumping the `viva-ecoli-core` pin or changing composites:

```bash
uv sync --extra engine
vivarium-workbench freeze --workspace .   # rewrites reports/frozen/
```

## Relationship to the engine

The engine lives at
**[`vivarium-collective/viva-ecoli-core`](https://github.com/vivarium-collective/viva-ecoli-core)**,
whose README links back here. Most investigations have migrated onto it and cite
`viva_ecoli_core.*` composites. A few earlier investigations (notably the
`v2ecoli-pdmp` jump-process work and the vEcoli ↔ v2ecoli comparison) still
reference the prior `v2ecoli` engine they were authored against; those are being
carried forward as the migration completes.
