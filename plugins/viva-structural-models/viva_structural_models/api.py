"""HTTP routes for the structural-models plugin.

Served under ``/api/plugins/structural-models/``. The plugin scans the workspace for every
study that produced a parsimony structural packing (``viz/3d/*.pack.json``) and exposes them so
the panel can let the user select between them and open each in the vendored parsimony viewer.
"""
from __future__ import annotations

import json
from pathlib import Path

from fastapi import APIRouter, Depends, Request
from vivarium_workbench.api.deps import get_workspace

router = APIRouter()


def _studies_root(ws: Path) -> Path:
    """Studies live at <workspace>/workspace/studies in viva-ecoli-studies, or <ws>/studies."""
    for cand in (ws / "workspace" / "studies", ws / "studies"):
        if cand.is_dir():
            return cand
    return ws / "workspace" / "studies"


def _title(study_dir: Path) -> str:
    y = study_dir / "study.yaml"
    if y.is_file():
        for line in y.read_text().splitlines():
            if line.startswith("title:"):
                return line.split(":", 1)[1].strip().strip('"').strip("'")
    return study_dir.name


def _meta_summary(meta_path: Path) -> dict:
    """Top ingredients + total count from an ecoli_3d.meta.json, if present."""
    try:
        m = json.loads(meta_path.read_text())
    except Exception:
        return {}
    ings = m.get("ingredients", {})
    if not isinstance(ings, dict) or not ings:
        return {}
    items = sorted(ings.items(), key=lambda kv: -(kv[1].get("count", 0) or 0))
    total = sum((v.get("count", 0) or 0) for v in ings.values())
    top = [{"name": v.get("display_name", k), "count": v.get("count", 0),
            "category": v.get("category", "")} for k, v in items[:8]]
    return {"n_ingredients": len(ings), "total_instances": total, "top": top}


def _discover(ws: Path) -> list[dict]:
    """Every study with a viz/3d/*.pack.json packing, newest study dirs last."""
    models: list[dict] = []
    root = _studies_root(ws)
    if not root.is_dir():
        return models
    for study_dir in sorted(root.iterdir()):
        d3 = study_dir / "viz" / "3d"
        if not d3.is_dir():
            continue
        for pack in sorted(d3.glob("*.pack.json")):
            try:
                doc = json.loads(pack.read_text())
            except Exception:
                doc = {}
            hosted = bool(doc.get("_hosted"))
            # hosted stub -> stream the real pack from its URL; local pack -> serve via plugin static? (large)
            pack_url = doc.get("pack_url")
            meta = pack.with_name(pack.stem.replace(".pack", "") + ".meta.json")
            state = doc.get("state") or pack.stem.replace(".pack", "").replace("ecoli_3d", "").strip("_") or "default"
            models.append({
                "study": study_dir.name,
                "title": _title(study_dir),
                "label": f"{_title(study_dir)} — {state}",
                "state": state,
                "pack_file": pack.name,
                "hosted": hosted,
                "pack_url": pack_url,            # absolute (R2) for hosted stubs; None for local-only
                "viewer_url": doc.get("viewer_url"),
                "available": bool(pack_url),     # can we stream it into the viewer right now?
                "summary": _meta_summary(meta) if meta.is_file() else {},
            })
    return models


@router.get("/models")
def models(ws: Path = Depends(get_workspace)) -> dict:
    """GET /api/plugins/structural-models/models — every structural packing in the workspace."""
    found = _discover(ws)
    # Pending placeholders: structural investigations whose models are not yet packed.
    pending = []
    root = _studies_root(ws)
    for inv_slug, note in (("detailed-envelope",
                            "Detailed-membrane model — pending the engine membrane ingredient "
                            "(viva-ecoli-core PR #1108); will pack a leaflet-resolved bilayer + "
                            "OPM protein footprints."),):
        if (root.parent / "investigations" / inv_slug).is_dir() and not any(m["study"].startswith("m0") for m in found):
            pending.append({"slug": inv_slug, "note": note})
    return {"ok": True, "count": len(found), "models": found, "pending": pending}


@router.get("/viewer-url")
def viewer_url(request: Request, ws: Path = Depends(get_workspace)) -> dict:
    """GET /api/plugins/structural-models/viewer-url?study=<s> — window-mode launch URL for one model.

    Opens the vendored viewer (served at /plugins/structural-models/viewer/) pointed at the model's
    pack via the viewer's own ?file= auto-load. Falls back to the model's own hosted viewer_url.
    """
    study = request.query_params.get("study")
    base = "/plugins/structural-models/viewer/index.html"
    for m in _discover(ws):
        if m["study"] == study or (study is None and m["available"]):
            if m.get("pack_url"):
                return {"url": f"{base}?file={m['pack_url']}"}
            if m.get("viewer_url"):
                return {"url": m["viewer_url"]}
            break
    return {"url": base}


@router.get("/ping")
def ping():
    return {"ok": True, "plugin": "structural-models"}
