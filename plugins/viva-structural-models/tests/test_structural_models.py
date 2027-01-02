"""The structural-models plugin registers cleanly and discovers structural packings."""
import json
from pathlib import Path

from vivarium_workbench.plugins import PluginRegistry

from viva_structural_models.api import _discover, _studies_root
from viva_structural_models.plugin import StructuralModelsPlugin


def test_structural_models_registers():
    plugin = StructuralModelsPlugin()
    assert plugin.name == "structural-models"
    reg = PluginRegistry(plugin)
    plugin.register(reg)
    c = reg.contributions()
    assert c.routers
    assert c.static_dir and c.static_dir.is_dir()
    assert c.ui_manifest and c.ui_manifest.is_file()
    # the parsimony viewer is vendored alongside the panel assets
    assert (c.static_dir / "viewer" / "index.html").is_file()
    assert (c.static_dir / "viewer" / "viewer.js").is_file()


def test_discover_finds_hosted_and_local_packings(tmp_path: Path):
    studies = tmp_path / "workspace" / "studies"
    # a hosted-stub packing (streams from an R2 url)
    birth = studies / "s01-birth" / "viz" / "3d"
    birth.mkdir(parents=True)
    (birth / "ecoli_3d.pack.json").write_text(json.dumps({
        "_hosted": True, "state": "birth",
        "pack_url": "https://example.r2.dev/ecoli-3d/ecoli_3d.pack.json",
        "viewer_url": "https://example.r2.dev/viewer/index.html"}))
    (birth / "ecoli_3d.meta.json").write_text(json.dumps({
        "ingredients": {"70S_ribosome": {"display_name": "70S ribosome", "count": 20000, "category": "Translation"}}}))
    (studies / "s01-birth" / "study.yaml").write_text('title: Birth and division\n')
    # a local-only packing (no pack_url -> not streamable yet)
    loc = studies / "s02-other" / "viz" / "3d"
    loc.mkdir(parents=True)
    (loc / "ecoli_3d_predivision.pack.json").write_text(json.dumps({"state": "division"}))

    found = _discover(tmp_path)
    assert _studies_root(tmp_path) == studies
    by_study = {m["study"]: m for m in found}
    assert by_study["s01-birth"]["available"] is True
    assert by_study["s01-birth"]["hosted"] is True
    assert by_study["s01-birth"]["title"] == "Birth and division"
    assert by_study["s01-birth"]["summary"]["total_instances"] == 20000
    assert by_study["s02-other"]["available"] is False
    assert by_study["s02-other"]["state"] == "division"
