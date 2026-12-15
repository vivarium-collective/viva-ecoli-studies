"""vEcoli <-> v2ecoli replication-initiation trigger adapter.

Study: ``vecoli-cmp-03-trigger-instrumentation``.

Both engines fire replication on the SAME rule ``M_cell / n_oriC >= M_critical(tau)``
but emit the trigger's inputs/outputs under different listener names (and vEcoli does
not emit ``critical_mass_per_oriC`` at all). This module maps each engine's per-tick
records onto ONE canonical schema so ``vecoli-cmp-04`` can compare the trigger
quantity-by-quantity and find where the two first diverge.

Field names are pinned against the sources, not guessed:

  v2ecoli  v2ecoli/processes/chromosome_replication.py:298-300
             listeners.replication_data.critical_initiation_mass
             listeners.replication_data.critical_mass_per_oriC   (emitted directly)
           number_of_oric      (distilled.pq column; scripts/extract_calibration_series.py:18)
           listeners.mass.cell_mass

  vEcoli   vEcoli/ecoli/processes/listeners/replication_data.py:41-44
             replication_data.number_of_oric, fork_coordinates, fork_domains, fork_unique_index
           listeners.mass.cell_mass
           critical_mass_per_oriC is NOT emitted -> DERIVE it:
             critical_mass_per_oriC = (cell_mass / number_of_oric) / critical_initiation_mass
           critical_initiation_mass = get_dna_critical_mass(tau), constant per media,
             supplied by the caller as ``m_crit_fg``.

Columns/keys are matched by SUFFIX (case-insensitive on the ``oriC`` vs ``oric`` tail),
because the distilled parquet flattens listener paths into prefixed column names.
"""

from __future__ import annotations

from collections.abc import Iterable

# The canonical trigger schema, in order. Every engine's rows are mapped onto exactly
# these keys so the two are directly comparable.
CANONICAL_FIELDS = [
    "time",
    "cell_mass_fg",
    "n_oric",
    "critical_initiation_mass_fg",
    "critical_mass_per_oric",
]

# canonical field -> the source-name suffix to match against (lowercased). ``time`` has
# no listener suffix; it is read from the ``time`` key directly.
_SUFFIX = {
    "cell_mass_fg": "cell_mass",
    "n_oric": "number_of_oric",
    "critical_initiation_mass_fg": "critical_initiation_mass",
    "critical_mass_per_oric": "critical_mass_per_oric",
}

_ENGINES = ("v2ecoli", "vecoli")


def match_column(columns: Iterable[str], canonical: str) -> str | None:
    """Return the source column/key whose name ends with ``canonical``'s suffix, else None.

    Matching is case-insensitive so a flattened ``...critical_mass_per_oriC`` column
    resolves for canonical ``critical_mass_per_oric``. ``canonical`` must be one of the
    non-``time`` CANONICAL_FIELDS.
    """
    suffix = _SUFFIX[canonical].lower()
    for col in columns:
        if str(col).lower().endswith(suffix):
            return col
    return None


def derive_critical_mass_per_oric(cell_mass: float, n_oric: float, m_crit: float) -> float:
    """``(cell_mass / n_oric) / m_crit`` — vEcoli's un-emitted trigger output.

    Returns NaN when ``n_oric`` is 0 (no origin -> the ratio is undefined; a cell with
    no oriC cannot initiate), so downstream code can drop those ticks cleanly.
    """
    if not n_oric:
        return float("nan")
    return (float(cell_mass) / float(n_oric)) / float(m_crit)


def _lookup(row: dict, canonical: str):
    key = match_column(row.keys(), canonical)
    return row[key] if key is not None else None


def canonical_rows(
    rows: Iterable[dict],
    *,
    engine: str,
    m_crit_fg: float | None = None,
) -> list[dict]:
    """Map an engine's per-tick records onto the canonical trigger schema.

    ``rows`` is an iterable of dicts keyed by each engine's own (possibly path-flattened)
    field names, each carrying a ``time`` key. ``engine`` is ``"v2ecoli"`` or ``"vecoli"``.

    For v2ecoli, ``critical_mass_per_oric`` and ``critical_initiation_mass`` are taken
    from the emitted values. For vEcoli they are not emitted: ``critical_initiation_mass``
    is taken from ``m_crit_fg`` (required) and ``critical_mass_per_oric`` is derived.
    """
    if engine not in _ENGINES:
        raise ValueError(f"engine must be one of {_ENGINES}, got {engine!r}")
    if engine == "vecoli" and m_crit_fg is None:
        raise ValueError(
            "vecoli rows need m_crit_fg (get_dna_critical_mass(tau)); vEcoli does not "
            "emit critical_initiation_mass / critical_mass_per_oriC"
        )

    out: list[dict] = []
    for row in rows:
        cell_mass = _lookup(row, "cell_mass_fg")
        n_oric = _lookup(row, "n_oric")
        cell_mass_f = None if cell_mass is None else float(cell_mass)
        n_oric_i = None if n_oric is None else int(n_oric)

        # critical_initiation_mass: emitted (v2ecoli) or supplied (vEcoli)
        m_crit_emitted = _lookup(row, "critical_initiation_mass_fg")
        if m_crit_emitted is not None:
            m_crit = float(m_crit_emitted)
        else:
            m_crit = None if m_crit_fg is None else float(m_crit_fg)

        # critical_mass_per_oric: emitted (v2ecoli) or derived (vEcoli / v2ecoli fallback)
        cmpo_emitted = _lookup(row, "critical_mass_per_oric")
        if cmpo_emitted is not None:
            cmpo = float(cmpo_emitted)
        elif cell_mass_f is not None and n_oric_i is not None and m_crit is not None:
            cmpo = derive_critical_mass_per_oric(cell_mass_f, n_oric_i, m_crit)
        else:
            cmpo = float("nan")

        out.append(
            {
                "time": row.get("time"),
                "cell_mass_fg": cell_mass_f,
                "n_oric": n_oric_i,
                "critical_initiation_mass_fg": m_crit,
                "critical_mass_per_oric": cmpo,
            }
        )
    return out
