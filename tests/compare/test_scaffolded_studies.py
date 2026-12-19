"""Scaffolded behavioral studies: structure now, honest placeholder render.

A scaffolded study has no readable observable yet, so its card states the
question, lists all three models as 'awaiting observable', carries the unblock
note, and contains NO fabricated numbers or grades.
"""
from __future__ import annotations

import re

import pytest

from scripts._compare.study_spec import load_study
from scripts._compare.report_cards import _sections_to_html
from scripts._compare.report_cards.scaffolded import build_scaffolded_section

SCAFFOLDED = ["cell-cycle-and-division", "gene-expression-proteome",
              "dna-replication", "stress-nutrient-shift"]


@pytest.mark.parametrize("slug", SCAFFOLDED)
def test_scaffolded_study_parses(slug):
    s = load_study(slug)
    assert s.status == "scaffolded"
    assert s.unblocked_by, f"{slug} has no unblocked_by note"
    assert s.candidate_ids == ["v2ecoli", "viva_ecoli_core"]


@pytest.mark.parametrize("slug", SCAFFOLDED)
def test_scaffolded_render_is_honest(slug):
    s = load_study(slug)
    html = _sections_to_html([build_scaffolded_section(s)])
    assert s.unblocked_by in html                 # the unblock note is shown
    for m in ("vEcoli", "v2ecoli", "viva_ecoli_core"):
        assert m in html                          # all three models listed
    assert "awaiting" in html.lower()
    # no fabricated numbers or grades
    assert not re.search(r"\d+\.\d+\s*%", html)   # no rel-deltas
    assert "✓" not in html and "✗" not in html and "◐" not in html  # no verdicts
