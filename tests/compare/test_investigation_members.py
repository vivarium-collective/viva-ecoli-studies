"""The investigation's members are the behavioral phenotype studies plus the
performance study, and load_investigation takes the MEMBERS route (not
specs_from_configs) now that comparison.configs is removed.
"""
from __future__ import annotations

from pathlib import Path

from scripts._compare.study_spec import (load_investigation, _context,
                                         _invest_dir, STUDIES_ROOT)

PHENOTYPES = [
    "initial-state-fidelity", "growth-and-doubling", "nutrient-response",
    "biomass-composition", "metabolism-and-energy", "statistical-robustness",
    "cell-cycle-and-division", "gene-expression-proteome", "dna-replication",
    "stress-nutrient-shift", "performance",
]


def test_members_are_the_ten_phenotypes():
    ctx = _context(_invest_dir("whole-cell-model-comparison"))
    assert ctx["members"] == PHENOTYPES
    assert not ctx.get("configs"), "comparison.configs must be removed (members route)"


def test_member_dirs_exist():
    for slug in PHENOTYPES:
        assert (Path(STUDIES_ROOT) / slug / "study.yaml").exists(), slug


def test_members_route_loads_phenotype_specs():
    _ctx, specs = load_investigation("whole-cell-model-comparison", skip_invalid=True)
    names = [s.name for s in specs]
    assert names == PHENOTYPES                 # members route, in order
    assert "with_aa" not in names              # NOT the media configs
