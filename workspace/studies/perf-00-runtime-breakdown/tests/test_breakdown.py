"""perf-00 acceptance: v2ecoli is compute-bound, framework is a minority.

Asserts over the recorded live-profile evidence (evidence/breakdown.json) so the
claim is re-checkable without re-running the ~15 s profiler every test pass.
"""
import json
from pathlib import Path

EV = Path(__file__).resolve().parents[1] / "evidence" / "breakdown.json"
D = json.loads(EV.read_text())
SPLIT = D["split_self_time_pct"]
KERNELS = D["top_kernels_self_pct"]


def test_framework_share_is_a_minority():
    # behavior: framework overhead is a flat minority (Amdahl ceiling ~6%)
    assert SPLIT["framework"] < 10.0, SPLIT
    assert SPLIT["compute"] > 85.0, SPLIT


def test_kernels_dominate():
    # behavior: the two biological kernels are the largest named slices
    fba = KERNELS["metabolism_fba_lp"]
    elong = KERNELS["polypeptide_elongation"]
    # each individually larger than the whole framework
    assert fba > SPLIT["framework"], (fba, SPLIT["framework"])
    assert elong > SPLIT["framework"], (elong, SPLIT["framework"])


def test_per_tick_cost_in_expected_band():
    # warmed tick ~73-90 ms (matches committed 83.8 ms/step doubling)
    assert 60.0 <= D["ms_per_tick_wall"] <= 100.0, D["ms_per_tick_wall"]
