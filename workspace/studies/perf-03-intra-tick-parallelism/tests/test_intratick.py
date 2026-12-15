"""perf-03 acceptance: nogil kernels bit-identical, but cyclic step network serializes -> ~1.0x realized."""
import json
from pathlib import Path
D = json.loads((Path(__file__).resolve().parents[1] / "evidence" / "intratick.json").read_text())

def test_nogil_prerequisites_shipped():
    assert "bit-identical" in D["nogil"]

def test_realized_speedup_is_one():
    assert D["realized_x"] == 1.0, D
    assert D["ceiling_x"] > 2.0, D
    assert "size 1" in D["why_realized_is_one"]
