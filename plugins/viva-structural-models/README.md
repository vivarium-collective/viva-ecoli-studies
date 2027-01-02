# viva-structural-models

A [vivarium-workbench](https://github.com/vivarium-collective/vivarium-workbench)
plugin that turns every structural **packing** in a workspace into something you
can open in the parsimony 3D viewer, and lets you **select between** them.

It scans each study for a parsimony pack (`viz/3d/*.pack.json`) and adds a
**Structural models** page to the left rail: a list of every packing (with its
molecule-instance count) beside an embedded viewer. Pick a model and it streams
into the vendored parsimony viewer. Studies whose structural model isn't packed
yet (e.g. a membrane model awaiting its engine ingredient) show up as *pending*.

## How it works

- **Discovery** (`api.py`): `GET /api/plugins/structural-models/models` walks
  `workspace/studies/*/viz/3d/*.pack.json`. A pack may be a **hosted stub**
  (`{"_hosted": true, "pack_url": "https://…r2.dev/…"}`) — the big packs
  (100–150 MB) stream from Cloudflare R2, which sends `Access-Control-Allow-Origin: *`
  — or a local pack. Counts come from the sibling `*.meta.json`.
- **Viewer**: the parsimony viewer (`index.html` + `viewer.js` + `obj-worker.js`,
  three.js from a CDN) is vendored under `static/viewer/` and served at
  `/plugins/structural-models/viewer/`. It auto-loads a pack from `?file=<url>`.
- **Panel** (`static/panel.js`, `page` mode): the model picker + an iframe of the
  viewer. `GET …/viewer-url` gives a window/full-screen launch URL for one model.

## Enable it

Installed as a path dependency of the `viva-ecoli-studies` repo and turned on in
its `workspace.yaml`:

```yaml
plugins:
  - structural-models
```

## Develop

```bash
pip install -e ".[dev]" && pytest
```
