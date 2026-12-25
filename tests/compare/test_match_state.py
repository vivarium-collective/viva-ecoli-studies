"""Cross-venv matched-state export (part C): serialization round-trip + the
reader path that the viva_ecoli_core arm uses WITHOUT importing vEcoli.
"""
from __future__ import annotations

import numpy as np
import pytest

from scripts.run_comparison_ensemble import (_match_state_path, _read_match_state,
                                              _vecoli_reference_state,
                                              _write_match_state)


def _fixture():
    ref_bulk = {"GLC[p]": 12, "PROTON[c]": 9999, "SpoT": 1}
    dt = np.dtype([("unique_index", "<i8"), ("_entryState", "<i1"), ("x", "<f8")])
    arr = np.zeros(3, dtype=dt)
    arr["unique_index"] = [0, 1, 2]
    arr["_entryState"] = [1, 1, 0]
    arr["x"] = [1.5, 2.5, 3.5]
    ref_unique = {"active_RNAP": (arr, 7), "active_ribosome": (arr.copy(), None)}
    return ref_bulk, ref_unique


def test_roundtrip_bulk_unique_and_meta(tmp_path):
    ref_bulk, ref_unique = _fixture()
    path = _match_state_path(str(tmp_path), "basal", 3)
    assert path.endswith("basal_seed03.npz")
    _write_match_state(path, ref_bulk, ref_unique)
    b2, u2 = _read_match_state(path)
    assert b2 == ref_bulk
    assert set(u2) == {"active_RNAP", "active_ribosome"}
    assert np.array_equal(u2["active_RNAP"][0], ref_unique["active_RNAP"][0])
    assert u2["active_RNAP"][0].dtype == ref_unique["active_RNAP"][0].dtype
    assert u2["active_RNAP"][1] == 7           # metadata int preserved
    assert u2["active_ribosome"][1] is None    # None metadata preserved


def test_reader_path_needs_no_vecoli(tmp_path):
    # The viva_ecoli_core arm (allow_compute=False) must load the pre-exported
    # anchor WITHOUT importing vEcoli. sim_data_path is None on this path.
    ref_bulk, ref_unique = _fixture()
    msf = _match_state_path(str(tmp_path), "basal", 0)
    _write_match_state(msf, ref_bulk, ref_unique)
    b2, u2 = _vecoli_reference_state(
        None, "basal", 0, None, match_state_file=msf, allow_compute=False)
    assert b2 == ref_bulk
    assert set(u2) == {"active_RNAP", "active_ribosome"}


def test_reader_raises_when_anchor_missing(tmp_path):
    missing = _match_state_path(str(tmp_path), "basal", 5)
    with pytest.raises(RuntimeError, match="run FIRST|in-process vEcoli build is disabled"):
        _vecoli_reference_state(
            None, "basal", 5, None, match_state_file=missing, allow_compute=False)
