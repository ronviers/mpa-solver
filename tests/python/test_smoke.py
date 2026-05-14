"""Smoke test for the Python bindings.

Runs after `pip install ./bindings/python`. Verifies that integrate(),
integrate_n(), correlator(), response_direct(), gfdr_locus(),
fit_invariants(), and linearize() all return NumPy-shaped output for a
trivial 2-mode call.
"""

from __future__ import annotations

import numpy as np
import pytest

import mpa_solver  # type: ignore


def test_version() -> None:
    v = mpa_solver.version()
    assert isinstance(v, str)
    assert v.startswith("2.")


def test_integrate_v0() -> None:
    s = mpa_solver.State()
    s.rho_A = 0.45
    s.rho_B = 0.55
    p = mpa_solver.Parameters()
    p.G0_A = 1.2
    p.G0_B = 1.1
    p.L_A = 1.0
    p.L_B = 1.0
    p.gamma_AB = -0.3
    p.rho_sat = 1.0
    p.D_noise = 0.0
    p.closure = mpa_solver.Closure.Lamb

    tr = mpa_solver.integrate(s, p, t_max=2.0, dt=0.001, sample_every=10)
    assert isinstance(tr["t"], np.ndarray)
    assert tr["t"].dtype == np.float64
    assert tr["t"].size == tr["rho_A"].size == tr["rho_B"].size
    assert tr["t"].size > 100
    assert np.all(np.isfinite(tr["rho_A"]))
    assert np.all(np.isfinite(tr["rho_B"]))


def test_integrate_n_2mode_matches_v0() -> None:
    """integrate_n with N=2 + Lamb + symmetric coupling matches v0 byte-for-byte."""
    # v0 call
    s = mpa_solver.State(); s.rho_A = 0.4; s.rho_B = 0.6
    p = mpa_solver.Parameters()
    p.G0_A = 1.2; p.G0_B = 1.1
    p.L_A = 1.0;  p.L_B = 1.0
    p.gamma_AB = -0.3; p.rho_sat = 1.0; p.D_noise = 0.005; p.seed = 7
    p.closure = mpa_solver.Closure.Lamb
    a = mpa_solver.integrate(s, p, t_max=1.0, dt=0.001, sample_every=5)

    # N-mode call
    ns = mpa_solver.NModeState(); ns.rho = [0.4, 0.6]
    np_ = mpa_solver.NModeParameters()
    np_.G0 = [1.2, 1.1]; np_.L = [1.0, 1.0]
    np_.gamma = [[0.0, -0.3], [-0.3, 0.0]]
    np_.rho_sat = [1.0]; np_.D_noise = 0.005; np_.seed = 7
    np_.closure = mpa_solver.Closure.Lamb
    b = mpa_solver.integrate_n(ns, np_, t_max=1.0, dt=0.001, sample_every=5)

    assert np.array_equal(a["rho_A"], b["rho"][0])
    assert np.array_equal(a["rho_B"], b["rho"][1])


def test_linearize() -> None:
    s = mpa_solver.State(); s.rho_A = 0.5; s.rho_B = 0.5
    p = mpa_solver.Parameters()
    p.G0_A = 1.2; p.G0_B = 1.2
    p.L_A = 1.0;  p.L_B = 1.0
    p.gamma_AB = -0.3; p.rho_sat = 1.0
    spec = mpa_solver.linearize(s, p)
    assert "eigenvalues" in spec
    assert len(spec["eigenvalues"]) == 2
    assert np.isfinite(spec["omega_RO"])
    assert np.isfinite(spec["gamma_RO"])


def test_gfdr_pipeline() -> None:
    """End-to-end: ensemble -> correlator -> response -> locus -> fit."""
    s = mpa_solver.State(); s.rho_A = 0.3; s.rho_B = 0.3
    p = mpa_solver.Parameters()
    p.G0_A = 0.6; p.G0_B = 0.6
    p.L_A = 1.0;  p.L_B = 1.0
    p.gamma_AB = 0.0; p.rho_sat = 1.0
    p.D_noise = 0.005
    p.closure = mpa_solver.Closure.Lamb

    N = 20
    ens = []
    for k in range(N):
        p.seed = 100 + k
        ens.append(mpa_solver.integrate(s, p, t_max=10.0, dt=0.005, sample_every=1))

    corr = mpa_solver.correlator(ens, equilibration=500, n_tau=50)
    resp = mpa_solver.response_direct(s, p, t_max=10.0, dt=0.005,
                                      equilibration_samples=500, n_tau=50,
                                      n_trajectories=N, perturbation_amplitude=1e-3)
    locus = mpa_solver.gfdr_locus(corr, resp)
    inv = mpa_solver.fit_invariants(locus)
    assert isinstance(inv["fitted_regime"], str)
    assert len(inv["fitted_regime"]) > 0
    assert np.isfinite(inv["X_r"])
    assert np.isfinite(inv["alpha_s"])
    assert np.isfinite(inv["N_f"])


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
