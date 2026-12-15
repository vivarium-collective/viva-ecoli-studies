# Performance investigation

**Where does a v2ecoli simulation spend its wall-clock time, and which engineering
levers deliver a real speedup versus which are capped by Amdahl's law?**

See [`investigation.yaml`](investigation.yaml) for the full question, hypothesis,
and verdict.

**Status: CLOSED.** All four member studies are materialized, backed by evidence,
and `verdict: supported`. The compute-bound headline was independently re-confirmed
**live this session** — a warmed cProfile of the real 55-process `ecoli_baseline`
(120-tick chunk) measured the process-bigraph framework at **6.0%** of a tick
(claim: ~6.2%), compute at 92.8%, at 86.4 ms/tick — see
[`studies/perf-00-runtime-breakdown/evidence/`](../../studies/perf-00-runtime-breakdown/evidence/).

## Verdict (short)

v2ecoli is **compute-bound**: the process-bigraph framework is only **~6%** of
runtime, so no framework rewrite (or native/Rust engine core) can beat ~6% here. A
cell doubling costs **~190 s wall for ~2527 s simulated** (~2600 ticks, ~73 ms/tick),
and that is **unchanged** by this session's framework wins — which are real but
**regime-specific**:

| Lever | Speedup | Regime | Helps v2ecoli? |
|---|---|---|---|
| Multi-rate scheduler (pb #270) | 8.8×–135× (grows with P) | mismatched-interval composites | No — v2ecoli is single-rate |
| Simulator bulk-binding (tellurium, now default) | ~2× update() | coupled external simulator | No — v2ecoli has no such boundary |
| FBA solver GLPK→HiGHS | steady-state parity (~4× cold-start) | v2ecoli FBA solve | Marginal — opt-in |
| Intra-tick parallelism | 2.55× ceiling, **~1.0× realized** | v2ecoli (serial step network) | No — as wired |

Intra-tick parallelism looked like the one no-approximation lever: the FBA solve is
the critical path (185 ms of a 472 ms tick) and HiGHS + the elongation kernel both
release the GIL (verified, 2.5–3.4× on threads; `nogil` kernels shipped bit-identical
in PR #861). **But it does not materialize as-wired (~1.0×):** the whole-cell step
network is cyclic — requester/listener steps read the `bulk` store the evolvers write —
so `determine_steps` returns a ready layer of size 1 every tick and `parallel_steps`
never fans out. Unlocking the 2.55× ceiling needs a process-bigraph scheduler feature
(start-of-tick snapshot-read annotations) — a separate, correctness-sensitive project.
So v2ecoli has **no easy no-approximation single-cell speedup**; the live levers are
that scheduler feature, solving FBA less often (science-gated), and Ray across cells.

## Studies

All four are `completed` / `verdict: supported`, with a passing test suite, a
rendered chart, and run provenance. Each lives under
[`workspace/studies/<slug>/`](../../studies/).

- **perf-00-runtime-breakdown** ✓ — where the time goes (92.8% compute / 6.0% framework, live profile).
- **perf-01-scheduler-multirate** ✓ — the #270 before/after (9×–136×), superlinear in P; not applicable to single-rate v2ecoli.
- **perf-02-simulator-binding** ✓ — bulk-binding (~2×, now the shipped default: viva-tellurium #26) + the GLPK→HiGHS parity finding.
- **perf-03-intra-tick-parallelism** ✓ — nogil kernels + GIL-release verified (PR #861), but ~1.0× realized: the cyclic step network serializes, so the 2.55× ceiling needs a pbg scheduler feature.

## Visualizations

```bash
python investigations/performance/code/build_report.py
# -> reports/figures/performance/performance_report.html  (interactive; gitignored artifact)
```

The report shows: the doubling-cost stat tiles, the runtime breakdown (magnitude
bar), the multi-rate O(P²)→O(P log P) scaling (line), and speedup-by-lever (bar,
green = helps a v2ecoli cell). All numbers are warmed, same-machine, fresh-cache
measurements — no synthetic data.

## Provenance

Measured on the Mac mini (12 cores), v2ecoli `origin/main`, seed 0, glucose basal,
fresh schema-4 ParCa cache. Framework/compute split from `Composite.timing_summary()`;
scheduler before/after via the `scheduler='scan'|'heap'` config on process-bigraph
`main`; HiGHS from the opt-in `MetabolismHighs` process.
