"""Phenotype studies reuse their CONDITION's run store (not a store keyed by the
study name), so the behavioral studies render over the existing per-condition
data without re-running. A study with no condition falls back to its name.
"""
from __future__ import annotations


def test_phenotype_study_reads_its_condition_store():
    from scripts.comparison_report_card import _study_store_dir

    class S:
        name = "initial-state-fidelity"
        condition = "basal"

    assert _study_store_dir("out/report", S()) == "out/report/basal"


def test_study_store_dir_falls_back_to_name():
    from scripts.comparison_report_card import _study_store_dir

    class S:
        name = "foo"
        condition = ""

    assert _study_store_dir("out/report", S()) == "out/report/foo"


def test_scaffolded_studies_partitioned_out_of_data_render():
    from scripts.comparison_report_card import _partition_scaffolded
    from scripts._compare.study_spec import load_investigation

    _ctx, specs = load_investigation("whole-cell-model-comparison", skip_invalid=True)
    ready, scaffolded = _partition_scaffolded(specs)
    assert {s.name for s in scaffolded} == {
        "dna-replication", "stress-nutrient-shift"}
    # a scaffolded study must not be in the data-rendered set
    assert "dna-replication" not in {s.name for s in ready}
    assert "initial-state-fidelity" in {s.name for s in ready}
    # gene-expression-proteome is now evaluated (reuses the basal runs for the
    # expression-machinery axes), so it renders with data, not as a stub.
    assert "gene-expression-proteome" in {s.name for s in ready}
    # performance is now evaluated too: the 3-engine sweep recorded per-arm
    # wall-clock + peak RSS (out/full_3way/<cond>/<arm>_perf.json), surfaced as
    # the runtime/memory-cost figure, so it renders with data, not as a stub.
    assert "performance" in {s.name for s in ready}
