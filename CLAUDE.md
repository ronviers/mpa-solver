# mpa-solver — discipline

This repo is a **numerical kernel**, not a framework, not a library of
observables, not a substrate model. It integrates the universal two-mode
kernel (cdv1 §"Universal two-mode kernel") and emits trajectory time-series.
Downstream consumers (the auditor, the relaxation Python work, anything else)
compute derived observables themselves.

## What lives here

- The integrator: RK4 (deterministic) and Euler–Maruyama (stochastic).
- The kernel closure: **Lamb stationary** for v0.
- A WASM build that exposes the same numerical surface to the browser.
- Five analytical-limit tests that pin the kernel against closed-form
  solutions where they exist.

## What does NOT live here

- **Observables.** `C(τ)`, `χ(τ)`, gFDR locus, k_frust, operator catalogue.
  Those belong to the consumer (auditor / relaxation), not the solver.
- **I/O of structured formats.** No CSV, no JSON file writers, no Parquet,
  no HDF5. The caller serializes if it wants to.
- **Substrate models.** No laser, no engine, no chemical, no neural. The
  kernel is substrate-neutral; substrate-specific work goes in `mpa-relaxation`
  or downstream repos.
- **Validation beyond NaN/Inf.** If the caller passes nonsense parameters,
  the integrator does what the math says. Caller is responsible.
- **Threading beyond an optional OpenMP loop for ensembles.** No
  thread-locals, no networking, no GUI, no logging beyond an error callback
  (which v0 doesn't even need).

If you find yourself adding any of the above — stop. It belongs in a
consumer repo.

## What's deferred (and to which version)

| Item                              | Version |
| --------------------------------- | ------- |
| Dynamic-bath closure              | v0.1    |
| Python bindings (pybind11)        | v0.1    |
| Caputo fractional memory          | v0.2    |
| RK45 adaptive stepping            | v0.3+   |
| Non-reciprocal coupling γ_AB≠γ_BA | v0.3+   |
| Operator-graph / k_frust topology | never (consumer concern) |

The order is set by what the consumers actually need next. v0.1 dynamic-bath
is gated on the relaxation repo characterizing which substrate-conditional
form is needed; don't bake in a placeholder.

## Reproducibility commitment

The auditor's `reproducibility_hash` per contract 02 depends on this library
being deterministic. **Bit-identity is load-bearing.** Concretely:

- No `-ffast-math` (IEEE-754 semantics preserved).
- RNG is `std::mt19937_64`, constructed locally from `params.seed` in each
  call. No global state.
- Box–Muller is implemented in-tree rather than calling
  `std::normal_distribution` (whose implementation is unspecified across
  libstdc++ / libc++ / MSVC STL).
- Two calls with identical `(state, params, t_max, dt, sample_every)`
  produce byte-identical `Trajectory` output. The reproducibility test
  asserts this with `memcmp` on each double.

If you ever change the numerical kernel in a way that breaks bit-identity
(e.g. reordering operations in the RK4 sum), bump the patch version and
note it in the commit. Consumers re-hash their fixtures on bumps.

## Repo conventions (shared with sibling `mpa-*`)

- Public GitHub repo at `github.com/ronviers/mpa-solver`. MIT licensed.
- `dev_profile.json` is gitignored — host-profile output can land here and
  must not be committed.
- Pre-commit hook with `gitleaks protect --staged --redact` is recommended;
  install steps in `H:\GWS1_Profiler\README.md`.
- Commits are co-authored per the sibling pattern.

## Sibling-repo relationships

- **`mpa-auditor`** — primary consumer of the WASM build. Drops
  `mpa_solver.{js,wasm,wrapper.js}` into `vendor/mpa-solver/` and replaces
  its analytical-template trajectory generation. The auditor owns the
  observables (`C(τ)`, `χ(τ)`, gFDR signatures).
- **`mpa-relaxation`** — will eventually consume the same kernel through
  Python bindings (v0.1). Substrate experiments stop rewriting the math.
- **`mpa-engine`** — frozen substrate-class repo, cited but not active.
  Predates the universal kernel.
- **`mpa-atlas`** — source of truth for the math itself
  (cdv1 / v9 spec documents). Thin-RFC discipline applies there; don't
  re-derive the framework here.

## When to extend vs. defer

The decision rule: extend the kernel only when a consumer is actively
blocked on the extension AND the extension is substrate-neutral. If a
consumer wants a substrate-specific shape, that shape belongs in the
consumer or in `mpa-relaxation`, not here.

Past temptations to resist:
- "Just add a config knob for X" — knobs are forever; structs are public API.
- "Just add one more observable" — observables are not this library.
- "Just add a logger" — error callback only, and only when a consumer asks.
- "Just one tiny CSV writer for the example" — `examples/chit_sweep` prints
  to stdout. That's the line.
