# mpa-solver

A small, tight C++17 library that integrates the **universal two-mode kernel**
from the MPA framework (cdv1 §"Universal two-mode kernel") and the v2
extensions: N-mode kernel, non-reciprocal coupling, dynamic-bath closure,
Caputo fractional memory, Milstein SDE scheme, gFDR observables, and
linearization at fixed points. Ships as a static C++ library plus WebAssembly
and Python bindings so the browser-side `mpa-auditor` and Python-side
`mpa-relaxation` can call the same numerical kernel.

v0 → v2 grew the surface; **the v0 2-mode Lamb path is preserved bit-for-bit**.
A captured fixture (`tests/fixtures/v0_reference_traj.json`) plus an explicit
backward-compat test gate prevent silent drift.

## Build (native)

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

CMake ≥ 3.16, a C++17 compiler. No system dependencies; Catch2 v3 is fetched
into the build tree via `FetchContent`. Optional CMake flags:

| Flag | Default | Effect |
| --- | --- | --- |
| `MPA_SOLVER_OPENMP=ON` | ON (native) | Parallelize `ensemble`/`ensemble_n` loop. |
| `MPA_SOLVER_BUILD_PYTHON=ON` | OFF | Build the pybind11 module. |
| `MPA_SOLVER_BUILD_WASM=ON` | OFF | Build the WASM bindings (requires `emcmake`). |
| `MPA_SOLVER_SIMD=ON` | ON (WASM) | Add `-msimd128` to the WASM hot path. |

## Build (WebAssembly)

```
emcmake cmake -S . -B build-wasm -DMPA_SOLVER_BUILD_WASM=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build-wasm -j
```

Outputs (in `build-wasm/bindings/wasm/`):

- `mpa_solver.js`    — Emscripten glue (ES module, factory: `createMpaSolverModule`)
- `mpa_solver.wasm`  — compiled module
- `wrapper.js`       — idiomatic JS API

## Build (Python)

```
pip install ./bindings/python
pytest tests/python/test_smoke.py
```

`pyproject.toml` uses scikit-build-core; `pybind11` is fetched via CMake.
NumPy arrays are returned for every numeric sequence.

## Public API

### v0 (2-mode entry points, byte-identity preserved)

```cpp
#include <mpa_solver/integrate.hpp>
using namespace mpa::solver;

Parameters p;
p.G0_A = 1.2; p.G0_B = 1.2;
p.L_A  = 1.0; p.L_B  = 1.0;
p.gamma_AB = -0.3;
p.rho_sat  = 1.0;
p.D_noise  = 0.0;
// v2 defaults — do not change v0 dispatch:
// p.closure    = Closure::Lamb;
// p.sde_scheme = SDEScheme::Milstein;   (additive noise: equivalent to EM)
// p.reciprocal = true;                  (gamma_BA treated as gamma_AB)

State s0{0.5, 0.5};
auto traj = integrate(s0, p, /*t_max*/ 50.0, /*dt*/ 0.001);
```

### v2 (N-mode, closures, observables, linearization)

```cpp
NModeParameters np;
np.G0       = {1.2, 1.2};
np.L        = {1.0, 1.0};
np.gamma    = {{0.0, -0.3}, {-0.3, 0.0}};
np.closure  = Closure::DynamicBath;   // or Caputo, or Lamb
np.D_noise  = 0.01;
np.seed     = 0xABC;
NModeState ns{{0.5, 0.5}, 1.0};
auto traj = integrate_n(ns, np, 50.0, 0.001);

// Ensemble over seeds; OpenMP-parallel when MPA_SOLVER_OPENMP=ON.
auto ens = ensemble_n(ns, np, 50.0, 0.001, /*N*/ 1000);

// gFDR observables (consume a 2-mode Trajectory ensemble).
auto corr = correlator(ens2, /*equilibration*/ 500, /*n_tau*/ 200);
auto resp = response_direct(s0, p, 50.0, 0.001, 500, 200, /*N*/ 200);
auto loc  = gfdr_locus(corr, resp);
auto inv  = fit_invariants(loc);
// inv.X_c, inv.X_r, inv.alpha_s, inv.P_s, inv.N_f, inv.fitted_regime

// Linearization at a state (2-mode).
Spectrum sp = linearize(s0, p);
// sp.omega_RO, sp.gamma_RO, sp.zeta, sp.Q
```

### Python

```python
import mpa_solver as ms

p = ms.Parameters()
p.G0_A = 1.2; p.L_A = 1.0;  # ...
tr = ms.integrate(s0, p, t_max=50.0, dt=0.001)
# tr["t"], tr["rho_A"], tr["rho_B"]  -- NumPy arrays

ens = [ms.integrate(s0, p, t_max=50.0, dt=0.001) for _ in range(1000)]
corr  = ms.correlator(ensemble=ens, equilibration=500, n_tau=200)
resp  = ms.response_direct(s0, p, 50.0, 0.001, 500, 200, 200)
locus = ms.gfdr_locus(corr, resp)
inv   = ms.fit_invariants(locus)
```

### JS (after `loadMpaSolver(url)`)

```js
const solver = await loadMpaSolver('./mpa_solver.js');

const traj = solver.integrate(
  { rho_A: 0.5, rho_B: 0.5 },
  { G0_A: 1.2, G0_B: 1.2, L_A: 1.0, L_B: 1.0, gamma_AB: -0.3, D_noise: 0.0 },
  50.0, 0.001
);

const nTraj = solver.integrateN(
  { rho: [0.5, 0.5] },
  { G0: [1.2, 1.2], L: [1.0, 1.0], gamma: [[0, -0.3], [-0.3, 0]],
    closure: "DynamicBath", D_noise: 0.005 },
  50.0, 0.001
);

const ens   = solver.ensemble({ rho_A: 0.5, rho_B: 0.5 }, params, 50, 0.001, 200);
const corr  = solver.observables.correlator(ens, 500, 100);
const resp  = solver.observables.responseDirect(s, params, 50, 0.001, 500, 100, 200);
const locus = solver.observables.gfdrLocus(corr, resp);
const inv   = solver.observables.fitInvariants(locus);
```

## Math

The universal kernel:

```
∂_t ρ_i = (G_{0,i}^eff − L_i) ρ_i − Σ_{j≠i} γ_{ij} ρ_i ρ_j + 𝒟_i[ρ; γ]
```

Closures:

- **Lamb**         — `G_{0,i}^eff = G_{0,i} / (1 + Σ_{j≠i} ρ_j / ρ_sat_i)`, `𝒟 ≡ 0`.
- **DynamicBath**  — `G_{0,i}^eff = G_{0,i} · B(t)`, with `dB/dt = γ_B(B_∞ − B) − Σ κ_i ρ_i B`.
- **Caputo**       — non-Markovian cross-coupling via sum-of-exponentials auxiliary
  modes `M_{ij,k}` (Beylkin-Monzón-style log-spaced fit). When `β_mem == 1.0`
  exactly, dispatch falls through to Lamb (the `(Markovian/Lamb)` annotation
  in the v2 handoff is taken as definitional).

Source of truth: [`mpa-atlas/framework/cdv1_compressed.md`](https://github.com/ronviers/mpa-atlas/blob/main/framework/cdv1_compressed.md).

## Tests

18 cases driven by Catch2 v3 (v0's 6 + v2's 12), all pass:

- `test_pure_exp`, `test_logistic`, `test_hopf_limit` — analytical limits
- `test_reproducibility`, `test_ensemble_smoke` — v0 stochastic gates
- `test_v0_backward_compat` — bit-identity against captured v0 fixture
- `test_n_mode_reduces_to_2` — N=2 dispatch is byte-identical to v0
- `test_dynamic_bath_lamb_limit` — bath tracks its quasi-equilibrium B*
- `test_caputo_markov_limit` — β=1 ⇒ byte-identical to Lamb
- `test_non_reciprocal_limit_cycle` — predator-prey period vs linearization
- `test_linearize_Q` — numerical Jacobian + 2x2 eigenvalues consistent
- `test_gfdr_regimes` — gFDR pipeline produces a labelled invariant set
- `test_milstein_em_agreement` — additive-noise: Milstein ≡ EM, byte-identical
- `test_reproducibility_v2` — per-closure seed-determinism

Plus `tests/python/test_smoke.py` (5 cases): version, integrate, integrate_n
== v0, linearize, gFDR pipeline.

## Reproducibility

Per-seed bit-identity is load-bearing (the auditor's `reproducibility_hash`
fields depend on it). `-ffast-math` is forbidden. RNG state is local to each
call, seeded only by `(params.seed, trajectory_index)`. OpenMP parallel
ensemble preserves per-seed bit-identity regardless of thread schedule.

## Benchmarks

Measured on an i9-13900KF under WSL2 Ubuntu-24.04 with `g++ 13.3.0 -O3`:

| Workload | Budget | Measured |
| --- | --- | --- |
| Single 2-mode trajectory, RK4, 100k steps (v0 path) | < 5 ms | 4.25 ms |
| Single 2-mode trajectory, Milstein/EM, 100k steps | ≤ 5 ms | 4.25 ms (additive: identical) |
| 1000-traj 2-mode ensemble, single-threaded | < 5 s | 3.78 s |
| 1000-traj N-mode ensemble, single-threaded (N=2, Lamb, dispatch to v0) | ≤ 5 s | 3.89 s |
| Same with OpenMP (32 threads on 13900KF) | ≤ 1 s | **0.23 s (16.6× speedup)** |

Reproduce: `./build/examples/bench_ensemble`, `./build/examples/bench_openmp`.

## License

MIT. See [`LICENSE`](LICENSE).
