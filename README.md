# mpa-solver

A small, tight C++17 library that integrates the **universal two-mode kernel**
from the MPA framework (cdv1 §"Universal two-mode kernel"). It does math,
nothing else — no I/O, no JSON, no logging, no opinion about parameters.
The artifact ships as a static library plus a WebAssembly build, so the
browser-side `mpa-auditor` can call the same numerics that downstream Python
work will eventually consume through pybind11.

This is the v0 implementation: RK4 + Euler–Maruyama, Lamb stationary closure,
symmetric coupling. Future versions add dynamic-bath closure (v0.1), Caputo
fractional memory (v0.2), and Python bindings (v0.1). Resist scope creep — see
[`CLAUDE.md`](CLAUDE.md) for the discipline.

## Build (native)

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

CMake ≥ 3.16, a C++17 compiler. No system dependencies; Catch2 v3 is fetched
into the build tree via `FetchContent`.

## Build (WebAssembly)

Requires the Emscripten SDK (`emsdk`).

```
emcmake cmake -S . -B build-wasm -DMPA_SOLVER_BUILD_WASM=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build-wasm -j
```

Outputs (in `build-wasm/bindings/wasm/`):

- `mpa_solver.js`    — Emscripten glue (ES module, factory: `createMpaSolverModule`)
- `mpa_solver.wasm`  — compiled module
- `wrapper.js`       — the idiomatic JS wrapper (copied unchanged from `bindings/wasm/`)

A minimal HTML smoke page lives at `examples/web/index.html`; serve the repo
root over HTTP (e.g. `python -m http.server`) and open `examples/web/`. Direct
`file://` won't work because ES-module fetches require a real origin.

## Public API

Three structs and two functions, all in `namespace mpa::solver`:

```cpp
#include <mpa_solver/integrate.hpp>

mpa::solver::Parameters p;
p.G0_A = 1.2;  p.G0_B = 1.2;
p.L_A  = 1.0;  p.L_B  = 1.0;
p.gamma_AB = -0.3;       // < 0 cooperative, > 0 competitive
p.rho_sat  = 1.0;
p.D_noise  = 0.0;        // 0 -> RK4; > 0 -> Euler-Maruyama
p.seed     = 0;

mpa::solver::State s0;
s0.rho_A = 0.5;  s0.rho_B = 0.5;

auto traj = mpa::solver::integrate(s0, p, /*t_max*/ 50.0, /*dt*/ 0.001);
// traj.t, traj.rho_A, traj.rho_B
```

`integrate()` returns a single trajectory; `ensemble(state, params, t_max, dt, N)`
returns `N` trajectories with seeds `{seed, seed+1, ..., seed+N-1}`. The
library carries no internal mutable state — two calls with identical
arguments produce bit-identical output. Non-finite values terminate the
trajectory early; no exceptions are thrown.

JS surface (after `loadMpaSolver(url)`):

```js
const solver = await loadMpaSolver('./mpa_solver.js');
const traj = solver.integrate(
  { rho_A: 0.5, rho_B: 0.5 },
  { G0_A: 1.2, G0_B: 1.2, L_A: 1.0, L_B: 1.0,
    gamma_AB: -0.3, rho_sat: 1.0, D_noise: 0.0, seed: 0 },
  50.0, 0.001, 1
);
// traj.t, traj.rho_A, traj.rho_B  (Float64Array)
```

## Math

The integrated equations (Lamb stationary closure) are:

```
∂_t ρ_A = (G0_A^eff − L_A) ρ_A − γ_AB ρ_A ρ_B
∂_t ρ_B = (G0_B^eff − L_B) ρ_B − γ_AB ρ_A ρ_B

G0_A^eff = G0_A / (1 + ρ_B / ρ_sat)
G0_B^eff = G0_B / (1 + ρ_A / ρ_sat)
```

With `D_noise > 0`, additive Wiener noise is added to each mode using
Euler–Maruyama with σ = √(2·D_noise). A positivity floor of `1e-12` is applied
to stochastic steps; the framework forbids ρ < 0.

Source of truth for the framework:
[`mpa-atlas/framework/cdv1_compressed.md`](https://github.com/ronviers/mpa-atlas/blob/main/framework/cdv1_compressed.md)
§ "Universal two-mode kernel".

## Tests

Five test files under `tests/`, all driven by Catch2 v3:

- `test_pure_exp`         — analytical exponential limit (γ=0, large ρ_sat)
- `test_logistic`         — symmetric logistic reduction (γ>0, large ρ_sat)
- `test_hopf_limit`       — cooperative coexistence fixed point (γ<0)
- `test_reproducibility`  — bit-identical output for identical (params, seed)
- `test_ensemble_smoke`   — 200-trajectory ensemble, variance grows then saturates

All tests must pass before tagging a release.

## Reproducibility

The `auditor` repo's `reproducibility_hash` fields per contract 02 depend on
this library being deterministic. `-ffast-math` is intentionally NOT enabled —
IEEE-754 semantics are load-bearing. Two calls with the same arguments
(including `seed`) produce byte-identical output across runs and across
deterministic-vs-stochastic mode boundaries.

## Benchmarks

Budget per the handoff (`§5.4`) and the first measurement from this repo,
taken on an i9-13900KF under WSL2 Ubuntu-24.04 with `g++ 13.3.0 -O3`:

| Workload                                            | Budget | Measured |
| --------------------------------------------------- | ------ | -------- |
| Single trajectory, `dt=0.001`, `t_max=100` (RK4)    | < 5 ms | 4.25 ms  |
| Ensemble of 1000 trajectories, same resolution (EM) | < 5 s  | 3.78 s   |

The ensemble benchmark uses competitive coupling (`γ=0.5`, `D_noise=0.001`)
with a large `ρ_sat` so trajectories are bounded by carrying capacity and
none terminate early. Reproduce with `./build/examples/bench_ensemble`.

## Pre-commit hook (recommended)

This repo is public. Install gitleaks per the user's standard recipe:

```
winget install gitleaks
# then add .git/hooks/pre-commit running `gitleaks protect --staged --redact`
```

See `H:\GWS1_Profiler\README.md` for the canonical install steps used across
all `mpa-*` repos.

## License

MIT. See [`LICENSE`](LICENSE).
