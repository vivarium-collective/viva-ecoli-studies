# Distilled-architecture investigation

**Does a biologically-organized, snapshot-reconcile composite reproduce
ecoli_baseline's behavior while being easier to understand and faster?**

See [`investigation.yaml`](investigation.yaml) for the question, hypothesis, and verdict.

## Status (Phase 0 + Rung 1, honest)

The shipped distilled cell is a **2-process subset** (complexation +
protein_degradation). Full-cell growth, mass, and division parity is **not assessed**.

| Study | Status | What is actually established |
|---|---|---|
| arch-00-parity | PROVEN (Phase 0) | Per-process fidelity: the two reused processes give bulk deltas bit-identical to baseline's path on matched initial state (uncontended). Harness: `v2ecoli/library/distilled_compare.py::compare_distilled_to_baseline`. |
| arch-01-metabolism-parity | ACHIEVED (Rung 1, single tick) + allocation PARTIAL | Single matched-input-tick metabolism FBA parity vs ecoli_baseline (seed 0, glucose-minimal): max divergence 0.0 on fluxes, objective, environment exchange, and full integer bulk delta. The bulk delta is full-path bit-identical (adapter -> reconcile_store -> gather); flux observables are tapped off the metabolism update, so they prove FBA determinism + input-assembly equivalence only. Harness: `compare_metabolism_single_tick`; tests `tests/test_metabolism_parity.py`. Integration is a smoke (`ecoli_distilled` `with_metabolism=True`, post-reconcile deriver), no trajectory claim. Deferred: multi-tick trajectory parity, baseline real allocator comparison. Limits: translation inputs zero at t=0, mass/translation inputs baseline-sourced, one seed, one condition. Allocation-equivalence continues as PARTIAL (`tests/test_distilled_parity.py`, `test_two_real_processes_contend_for_shared_pool`). |
| arch-02-txtl-loop | WIRED (Rung 2b) + TIERED PARITY + BEHAVIORAL | `with_txtl=True` runs transcript/polypeptide initiation + elongation. Polymerize kernels bit-identical given a matched grant; contended allocation vs baseline's real Allocator rounding-level (symmetric consumers only); initiation matched-seed only. Behavioral capabilities (RNA/protein produced, NTP/AA consumed, RNAP/ribosomes active, no negative pools, consumption==grant under scarcity) anchored to baseline over the same short window (`tests/test_txtl_behavior.py`). Limits: frozen regulation, pre-steady-state, one seed/condition, GLPK. |
| arch-02-adaptive-fba | SCAFFOLD / DEFERRED | Adaptive FBA cadence (event triggers + LP-sensitivity drift + pool-nonnegativity guard). Metabolism now wired opt-in (Rung 1); no adaptive cadence implemented. No results. |
| arch-03-performance | SCAFFOLD / DEFERRED | Wall-time breakdown, parallel_steps speedup, GIL map. `parallel_steps=True` is bit-identical to serial on pb 1.8.3; speedup awaits heavier GIL-releasing processes. No results. |

## Studies

- **arch-00-parity**, **arch-01-metabolism-parity**, **arch-02-txtl-loop**, **arch-02-adaptive-fba**, **arch-03-performance**

No metrics are reported for the deferred studies.
