# v2ecoli-studies

Investigations and studies for **v2ecoli**, the whole-cell *E. coli* model built
on process-bigraph (partitioned architecture).

This is a **pure studies workspace**: it holds the research content —
investigations, studies, their results, figures, references, and run
provenance — but **not** the simulator. The engine (the `v2ecoli` Python
package, its composites, ParCa reconstruction, and large model blobs) lives in
the separate **private** repository
[`vivarium-collective/v2ecoli`](https://github.com/vivarium-collective/v2ecoli)
and is pinned here as a git dependency.

## What's public, and what reproducing requires

The **results are public**: every investigation and study — its question,
design, findings, verdicts, acceptance tests, and committed figures — is in this
repository and browsable without the engine.

**Re-running or reproducing** a study requires installing the `v2ecoli` engine,
which means **access to the private `vivarium-collective/v2ecoli` repository**.
Without that access you can read and browse everything, but you cannot execute
the composites.

## Layout

```
workspace.yaml                 # workspace manifest (layout, runtime, imports, registry)
workspace/
  investigations/              # 10 investigations (colonies, dnaa-replication, pdmp, …)
  studies/                     # 59 studies (study.yaml + viz/ + sims/ + charts/)
  references/                  # papers, expert docs
  experiments/
reports/figures/               # figures referenced by studies via file:reports/figures/...
scripts/                       # study runner scripts (engine-coupled; need engine access)
```

Studies cite composites by the engine's dotted paths (`v2ecoli.composites.*`,
plus imported packages such as `pbg_copasi.*` and `viva_munk.*`). The imported
packages and their git pins are declared in `workspace.yaml` and `pyproject.toml`.

## Install

Two modes, because the engine is private but the results are public:

```bash
# Browse + re-publish the read-only dashboard (public deps only; no engine).
# The dashboard is published from a frozen snapshot (reports/frozen/), so this
# never imports the private engine.
uv sync

# Re-run / reproduce a study (requires access to the private v2ecoli repo).
uv sync --extra engine
```

`v2ecoli` is declared as the optional `engine` extra for exactly this reason:
the public publish path must not try to clone the private engine. The
`pyproject.toml` replicates the engine's `[tool.uv.sources]` git pins (git pins
do not propagate transitively through a git dependency) and pins `v2ecoli`
itself to `main`.

## Published dashboard

A read-only, no-server snapshot of every investigation and study is published to
**https://v2ecoli-studies.vivaworkbench.org** (hub mode) by
`.github/workflows/publish-dashboard.yml`, built from the committed
`reports/frozen/` snapshot. Re-freeze the snapshot (on a host with engine access)
after bumping the `v2ecoli` pin or changing composites:

```bash
uv sync --extra engine
vivarium-workbench freeze --workspace .   # rewrites reports/frozen/
```

## Relationship to the engine repo

The investigations/studies currently **also still live** in the engine repo
(`vivarium-collective/v2ecoli`, under `workspace/`). This repository is a
standalone copy of that workspace; the engine-repo copy has not been removed.
