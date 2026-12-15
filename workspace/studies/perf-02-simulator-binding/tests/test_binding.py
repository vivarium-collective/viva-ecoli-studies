"""perf-02 acceptance: bulk-binding is regime-specific (~2x, external boundary); HiGHS is cold-start-only."""
import json
from pathlib import Path
D = json.loads((Path(__file__).resolve().parents[1] / "evidence" / "binding.json").read_text())

def test_bulk_binding_is_regime_specific():
    b = D["bulk_binding"]
    assert 1.5 <= b["speedup_x"] <= 2.5, b
    assert b["applies_to_v2ecoli"] is False

def test_higgs_is_cold_start_only():
    f = D["fba_solver_swap"]
    assert f["steady_state_speedup_x"] == 1.0, f     # steady-state parity
    assert f["cold_start_speedup_x"] >= 2.0, f
    assert "GLPK stays default" in f["decision"]
