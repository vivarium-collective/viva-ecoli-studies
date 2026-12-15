"""perf-01 acceptance: multi-rate scheduler is superlinear, grows with P, and does not help single-rate v2ecoli."""
import json
from pathlib import Path
D = json.loads((Path(__file__).resolve().parents[1] / "evidence" / "scheduler.json").read_text())

def test_scheduler_speedup_grows_with_P():
    rows = sorted(D["rows"], key=lambda r: r["P"])
    sp = [r["speedup"] for r in rows]
    assert sp == sorted(sp), sp              # monotonically increasing
    assert sp[0] >= 8.0 and sp[-1] >= 100.0, sp

def test_single_rate_v2ecoli_unaffected():
    assert D["applies_to_v2ecoli"] is False
