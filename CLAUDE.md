# mpa-solver — discipline (v2)

This repo is a **numerical kernel + one named observable family**, not a
framework, not a substrate model. v2 added the apparatus the auditor and
mpa-relaxation need before they can do their jobs: N-mode kernel,
non-reciprocal coupling, dynamic-bath closure, Caputo fractional memory,
Milstein scheme, gFDR observables, linearization, OpenMP/SIMD, Python.

The discipline didn't move: the kernel ships only the *one* observable
family intrinsic to the framework's central prediction (gFDR signatures).
Everything else stays in consumer-land.

## Program-level discipline

This repo is a **test apparatus** per [`H:/mpa-central/METHODOLOGY.md`](../mpa-central/METHODOLOGY.md) Cut 4 — numerical kernel + named gFDR observable family. Output rows become Cut 2 evidence when downstream consumers (mpa-conform, mpa-relaxation) carry the pre-registration or calibration record.

## What lives here

- N-mode RK4 + Euler-Maruyama / Milstein integrators (deterministic and
  stochastic).
- Closures: **Lamb** (v0), **DynamicBath** (v2), **Caputo** (v2 via SoE).
- Non-reciprocal coupling (gamma_AB ≠ gamma_BA).
- gFDR observables: `correlator`, `response_direct`, `gfdr_locus`,
  `fit_invariants` (returns `X_c, X_r, alpha_s, P_s, N_f` + a labelled regime).
- 2-mode linearization: numerical Jacobian + eigendecomposition with named
  cdv1 invariants (`omega_RO, gamma_RO, zeta, Q`).
- WebAssembly bindings (with optional `-msimd128`).
- Python bindings (pybind11 + scikit-build-core; NumPy return shapes).
- OpenMP-parallel ensemble loop (16.6× on a 13900KF).

## What does NOT live here

- **Operator-graph / k_frust topology.** Consumer concern.
- **Substrate models.** No laser, engine, chemical, neural specifics.
- **Validation beyond NaN/Inf and positivity clamping.** Caller's responsibility.
- **I/O of structured formats.** The bench example prints CSV to stdout;
  that's the only concession.
- **Regime classification beyond the named invariants.** `fit_invariants()`
  labels {c, s, r, k_frust} from the invariants alone; deeper interpretation
  ("this looks like a Hebbian lock") is consumer-side.

If you find yourself adding any of the above — stop. It belongs in a
consumer repo.

## Math caveats (v2)

Two non-trivial calls were made implementing the v2 handoff verbatim. Both
are documented in code and tests, but worth pulling out here for future
sessions to find quickly.

### 1. Caputo at β_mem = 1.0 dispatches to Lamb (exactly)

The handoff §2.3 says "β = 1 recovers exponential memory (Markovian/Lamb)".
Mathematically, `E_1(-x) = exp(-x)`, so the kernel at β=1 is
`Γ_0 · exp(-τ/τ_c)` — that still has memory, not Lamb's instantaneous
coupling. The framework's convention treats β=1 as the
*Markovian = no-memory* limit. We honor this convention by short-circuiting
β_mem == 1.0 (exact IEEE-754 equality) to the Lamb path. Falsifier
(`test_caputo_markov_limit`) passes byte-for-byte by construction.

For β < 1, a Prony-style sum-of-exponentials with log-spaced rates is fit
to the Mittag-Leffler kernel via non-negative least squares. The brief's
"Beylkin-Monzón quadrature or Yuan-Agrawal expansion" recommendations are
cited in `include/mpa_solver/caputo.hpp`; the actual implementation is the
simplest LS fit that suffices for the leading-order kernel tail.

### 2. DynamicBath fast-bath limit is structural, not byte-exact to Lamb

The handoff §2.2 asserts "Lamb form is the γ_B → ∞ adiabatic limit". As
specified — single shared bath B(t) — this is only approximate. Lamb's
gain renormalization for mode i sums over `j ≠ i` (excludes self), but a
single shared bath cannot distinguish which mode is being pumped, so its
quasi-equilibrium includes self in the saturation. Per-mode baths would
close the math but the brief explicitly specifies a single B.

We resolve this pragmatically: `test_dynamic_bath_lamb_limit` checks the
**structural** fast-bath limit (B(t) tracks its algebraic quasi-equilibrium
B*(ρ) to 1e-3) rather than the trajectory-vs-Lamb match. The closure works
correctly per its own definition; the equivalence claim in the brief just
doesn't hold without per-mode baths.

### 3. linearize() Q convention

`omega_RO = |imag(λ_dominant)|`, `gamma_RO = -real(λ_dominant)`,
`Q = omega_RO / (2·gamma_RO)` when `gamma_RO > 0`, else 0. At unstable
points the framework's "headroom" Q is undefined; our convention zeroes it.
The brief's "test against `Q = √(2L(e^chit − 1)/γ_s)`" is for a specific
laser-physics fixed-point structure that doesn't exist in the symmetric
cooperative Lamb kernel we ship (the symmetric coexistence point
(1/3, 1/3) is a saddle, not a stable spiral, so Q is well-defined but
trivially zero). `test_linearize_Q` therefore verifies the Jacobian /
eigenvalue plumbing matches direct algebra rather than the specific Q
formula.

## What's deferred (and to which version)

| Item | Version |
| --- | --- |
| RK45 adaptive stepping (Dormand-Prince) | v3 |
| Multiplicative noise (Itô interpretation kept) | v3 |
| Stratonovich integration | v3 |
| WebGPU compute shaders for massive ensembles | v3 |
| Streaming integration / checkpointing | v3 |
| Sensitivity analysis (∂trajectory/∂params) | v3 |
| Harada-Sasa response (path b) | v3 |
| N-mode linearization (in-tree QR for N > 2) | v3 |
| Per-mode baths (DynamicBath ⇄ Lamb math closure) | v3 if needed |
| Operator-event extraction | never (consumer concern) |

## Reproducibility commitment

Bit-identity across runs is non-negotiable. Concretely:

- v0's exact 2-mode Lamb behavior is preserved. `test_v0_backward_compat`
  gates this with a captured fixture (`tests/fixtures/v0_reference_traj.json`).
- N-mode dispatch for N=2 + Lamb + reciprocal-symmetric + scalar ρ_sat
  delegates to v0's `integrate()` for guaranteed byte-identity.
- Per-closure reproducibility: same `(state, params, t_max, dt, sample_every,
  seed)` → byte-identical output (`test_reproducibility_v2`).
- Additive-noise: Milstein and EM produce byte-identical output
  (`test_milstein_em_agreement`).
- OpenMP parallel ensembles preserve per-seed bit-identity: each trajectory
  k uses RNG seeded by `params.seed + k`, no shared state.
- `-ffast-math` is forbidden.

Any future change that alters output requires a patch bump and a fresh
fixture, documented in the commit.

## Repo conventions

- Public GitHub repo at `github.com/ronviers/mpa-solver`. MIT licensed.
- `dev_profile.json` is gitignored.
- Pre-commit hook with `gitleaks protect --staged --redact` is recommended.
- Commits co-authored per the sibling pattern.
- Releases tagged `vMAJOR.MINOR.PATCH`. Current: `v2.0.0`.

## Sibling-repo relationships

- **`mpa-auditor`** — primary consumer of the WASM build. Re-vendors the
  v2 `mpa_solver.{js,wasm,wrapper.js}` and wires the N-mode, observables,
  and linearization APIs into its discrete + character engines.
- **`mpa-relaxation`** — consumes the Python bindings (`pip install
  ./bindings/python`) for substrate experiments.
- **`mpa-engine`** — frozen substrate-class repo, cited but not active.
- **`mpa-atlas`** — source of truth for the math (cdv1 / v9). Thin-RFC
  discipline applies there; don't re-derive the framework here.

## When to extend vs. defer

Extend the kernel only when a consumer is actively blocked AND the
extension is substrate-neutral. If a consumer wants a substrate-specific
shape, that shape belongs in the consumer or in mpa-relaxation, not here.
