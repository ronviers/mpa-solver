// src/integrate_nmode.cpp
//
// N-mode integrator. Supports Lamb, DynamicBath, and Caputo closures, with
// either deterministic RK4 (D_noise == 0) or Euler-Maruyama / Milstein
// (D_noise > 0). For additive noise (the only v2 path) Milstein and EM
// produce byte-identical output; the scheme selector is wired in for v3
// multiplicative-noise work.
//
// Byte-identity dispatch: when the call is structurally equivalent to v0's
// 2-mode Lamb path (N=2, Lamb closure, reciprocal-symmetric coupling, scalar
// rho_sat) we delegate to the v0 `integrate()` function so the 2-mode kernel
// numerics remain bit-exact. test_v0_backward_compat and
// test_n_mode_reduces_to_2 both rely on this dispatch.

#include <cmath>
#include <cstddef>
#include <random>

#include "mpa_solver/caputo.hpp"
#include "mpa_solver/integrate.hpp"
#include "mpa_solver/nmode_kernel.hpp"
#include "mpa_solver/stochastics.hpp"

namespace mpa::solver {

namespace {

constexpr double RHO_MIN = 1e-12;

bool finite_all(const std::vector<double>& v) {
  for (double x : v) if (!std::isfinite(x)) return false;
  return true;
}

// Returns true iff the N-mode call exactly matches v0's 2-mode Lamb path.
// Caller can then re-pack and dispatch to v0 `integrate()` for byte-identity.
bool can_dispatch_v0(const NModeState& s, const NModeParameters& p) {
  if (p.G0.size() != 2) return false;
  if (p.L.size() != 2) return false;
  if (p.gamma.size() != 2) return false;
  if (p.gamma[0].size() != 2 || p.gamma[1].size() != 2) return false;
  if (s.rho.size() != 2) return false;
  if (p.closure != Closure::Lamb) return false;

  // Scalar rho_sat or two-element with equal values.
  if (p.rho_sat.empty()) return false;
  const double rs0 = p.rho_sat[0];
  for (std::size_t i = 1; i < p.rho_sat.size(); ++i) {
    if (p.rho_sat[i] != rs0) return false;
  }

  // Reciprocal symmetric: gamma[0][1] must equal gamma[1][0].
  if (p.gamma[0][1] != p.gamma[1][0]) return false;
  return true;
}

NModeTrajectory dispatch_v0(NModeState s0, NModeParameters p,
                            double t_max, double dt, std::size_t sample_every) {
  Parameters vp;
  vp.G0_A     = p.G0[0];
  vp.G0_B     = p.G0[1];
  vp.L_A      = p.L[0];
  vp.L_B      = p.L[1];
  vp.gamma_AB = p.gamma[0][1];
  vp.rho_sat  = p.rho_sat[0];
  vp.D_noise  = p.D_noise;
  vp.seed     = p.seed;
  vp.closure  = Closure::Lamb;
  // sde_scheme: v0 integrate() doesn't read this; Milstein==EM for additive.
  vp.sde_scheme = p.sde_scheme;

  State vs;
  vs.rho_A = s0.rho[0];
  vs.rho_B = s0.rho[1];

  Trajectory tr = integrate(vs, vp, t_max, dt, sample_every);

  NModeTrajectory out;
  out.t = std::move(tr.t);
  out.rho.resize(2);
  out.rho[0] = std::move(tr.rho_A);
  out.rho[1] = std::move(tr.rho_B);
  out.clamp_events = tr.clamp_events;
  return out;
}

// ---- General N-mode RK4 step ----
//
// Closure-effective gain:
//   Lamb         -> lamb_g_eff(p, rho, i)
//   DynamicBath  -> p.G0[i] * B
//   Caputo       -> Lamb dispatch when beta_mem == 1.0; otherwise SoE.
//
// `mem_term[i]` is the precomputed sum over j of Caputo cross-coupling at
// the current substep (0 for Lamb / DynamicBath).

struct CaputoState {
  bool active = false;
  std::size_t K = 0;
  std::size_t N = 0;
  // M[i][j][k]: auxiliary mode k for cross-pair (i,j). Only j>i populated;
  // the (j,i) contribution shares the same aux modes (kernel is symmetric
  // under (i,j) swap because we treat gamma as fed-through unchanged in v2's
  // Caputo path — non-reciprocal Caputo is a v3 extension).
  std::vector<std::vector<std::vector<double>>> M;
  // SoE weights/rates per pair; for v2 we use the same kernel per pair
  // (single beta_mem, tau_c, Gamma_0 derived from gamma[i][j]).
  detail::CaputoSoE soe;
  // gamma_eff[i][j] used for the Caputo path's *non-memory* coupling.
  std::vector<std::vector<double>> gamma_eff;
};

void caputo_init(CaputoState& cs, const NModeParameters& p) {
  cs.N = p.G0.size();
  cs.K = p.caputo_K;
  cs.active = (p.closure == Closure::Caputo && p.beta_mem != 1.0);
  if (!cs.active) return;
  cs.M.assign(cs.N, std::vector<std::vector<double>>(
                        cs.N, std::vector<double>(cs.K, 0.0)));
  // Use absolute-value gamma as Gamma_0 amplitude; sign is reattached on use.
  // The SoE captures the kernel SHAPE; per-pair gamma scaling is folded in
  // multiplicatively via gamma_eff.
  cs.soe = detail::build_soe(p.beta_mem, p.tau_c, 1.0, cs.K);
  cs.gamma_eff.assign(cs.N, std::vector<double>(cs.N, 0.0));
  for (std::size_t i = 0; i < cs.N; ++i)
    for (std::size_t j = 0; j < cs.N; ++j)
      cs.gamma_eff[i][j] = p.gamma[i][j];
}

// Evaluate the Caputo cross-coupling memory term for mode i at the current M.
double caputo_mem_term(const CaputoState& cs, std::size_t i) {
  if (!cs.active) return 0.0;
  double total = 0.0;
  for (std::size_t j = 0; j < cs.N; ++j) {
    if (j == i) continue;
    double sum_k = 0.0;
    for (std::size_t k = 0; k < cs.K; ++k) {
      sum_k += cs.soe.w[k] * cs.M[i][j][k];
    }
    total += cs.gamma_eff[i][j] * sum_k;
  }
  return total;
}

// Advance the Caputo auxiliary modes via an analytical step under frozen rho:
//   M_k(t+dt) = M_k(t) * exp(-lambda_k * dt) + (rho_i*rho_j/lambda_k) * (1 - exp(-lambda_k*dt))
// This is unconditionally stable regardless of lambda_k vs dt and preserves
// the SoE structure exactly.
void caputo_advance(CaputoState& cs,
                    const std::vector<double>& rho,
                    double dt) {
  if (!cs.active) return;
  for (std::size_t i = 0; i < cs.N; ++i) {
    for (std::size_t j = 0; j < cs.N; ++j) {
      if (j == i) continue;
      const double drive = rho[i] * rho[j];
      for (std::size_t k = 0; k < cs.K; ++k) {
        const double lam = cs.soe.lambda[k];
        const double e = std::exp(-lam * dt);
        cs.M[i][j][k] = cs.M[i][j][k] * e + drive * (1.0 - e) / lam;
      }
    }
  }
}

// Effective gain under the selected closure.
double g_eff(const NModeParameters& p, const std::vector<double>& rho,
             double B, std::size_t i) {
  switch (p.closure) {
    case Closure::Lamb:        return detail::lamb_g_eff(p, rho, i);
    case Closure::DynamicBath: return p.G0[i] * B;
    case Closure::Caputo: {
      // beta_mem == 1 already dispatched away; here the gain stays Lamb-shaped.
      return detail::lamb_g_eff(p, rho, i);
    }
  }
  return p.G0[i];
}

void clamp_pos(std::vector<double>& v, std::size_t& clamp_count) {
  for (auto& x : v) {
    if (x < RHO_MIN) { x = RHO_MIN; ++clamp_count; }
  }
}

void rk4_step(NModeParameters& p,
              std::vector<double>& rho,
              double& B,
              CaputoState& cs,
              double dt,
              std::size_t& clamp_count) {
  const std::size_t N = rho.size();
  const bool has_bath = (p.closure == Closure::DynamicBath);

  auto compute_drift = [&](const std::vector<double>& rho_arg, double B_arg,
                           std::vector<double>& d_rho, double& d_B) {
    for (std::size_t i = 0; i < N; ++i) {
      const double g  = g_eff(p, rho_arg, B_arg, i);
      const double mt = caputo_mem_term(cs, i);
      d_rho[i] = detail::nmode_drift(p, rho_arg, i, g, mt);
    }
    if (has_bath) d_B = detail::bath_drift(p, rho_arg, B_arg);
    else          d_B = 0.0;
  };

  std::vector<double> k1(N), k2(N), k3(N), k4(N);
  std::vector<double> tmp(N);
  double kb1 = 0, kb2 = 0, kb3 = 0, kb4 = 0;

  compute_drift(rho, B, k1, kb1);

  for (std::size_t i = 0; i < N; ++i) tmp[i] = rho[i] + 0.5 * dt * k1[i];
  compute_drift(tmp, B + 0.5 * dt * kb1, k2, kb2);

  for (std::size_t i = 0; i < N; ++i) tmp[i] = rho[i] + 0.5 * dt * k2[i];
  compute_drift(tmp, B + 0.5 * dt * kb2, k3, kb3);

  for (std::size_t i = 0; i < N; ++i) tmp[i] = rho[i] + dt * k3[i];
  compute_drift(tmp, B + dt * kb3, k4, kb4);

  for (std::size_t i = 0; i < N; ++i) {
    rho[i] += (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
  }
  if (has_bath) B += (dt / 6.0) * (kb1 + 2.0 * kb2 + 2.0 * kb3 + kb4);

  clamp_pos(rho, clamp_count);
  if (has_bath && B < RHO_MIN) { B = RHO_MIN; ++clamp_count; }

  // Advance Caputo aux modes with the post-step rho.
  caputo_advance(cs, rho, dt);
}

void em_step(NModeParameters& p,
             std::vector<double>& rho,
             double& B,
             CaputoState& cs,
             double dt,
             detail::BoxMuller& rng,
             double sigma,
             double sqrt_dt,
             std::size_t& clamp_count) {
  const std::size_t N = rho.size();
  const bool has_bath = (p.closure == Closure::DynamicBath);

  std::vector<double> drift(N);
  for (std::size_t i = 0; i < N; ++i) {
    const double g  = g_eff(p, rho, B, i);
    const double mt = caputo_mem_term(cs, i);
    drift[i] = detail::nmode_drift(p, rho, i, g, mt);
  }
  double drift_B = has_bath ? detail::bath_drift(p, rho, B) : 0.0;

  for (std::size_t i = 0; i < N; ++i) {
    const double xi = rng.next_normal();
    rho[i] += drift[i] * dt + sigma * sqrt_dt * xi;
  }
  if (has_bath) B += drift_B * dt;  // bath is deterministic in v2

  clamp_pos(rho, clamp_count);
  if (has_bath && B < RHO_MIN) { B = RHO_MIN; ++clamp_count; }

  caputo_advance(cs, rho, dt);
}

}  // namespace

NModeTrajectory integrate_n(NModeState initial,
                            NModeParameters params,
                            double t_max,
                            double dt,
                            std::size_t sample_every) {
  // Caputo at beta_mem == 1.0 is by construction the Lamb instantaneous
  // coupling — short-circuit to the Lamb path so the v0-equivalence test
  // gate stays bit-exact.
  if (params.closure == Closure::Caputo && params.beta_mem == 1.0) {
    params.closure = Closure::Lamb;
  }

  if (can_dispatch_v0(initial, params)) {
    return dispatch_v0(initial, params, t_max, dt, sample_every);
  }

  NModeTrajectory traj;
  if (!(dt > 0.0) || !(t_max > 0.0) || sample_every == 0) return traj;

  const std::size_t N = params.G0.size();
  if (N == 0 || initial.rho.size() != N) return traj;
  if (params.L.size() != N || params.gamma.size() != N) return traj;
  if (params.rho_sat.empty()) params.rho_sat = {1.0};
  if (params.kappa.empty())   params.kappa.assign(N, 0.1);

  const std::size_t total_steps =
      static_cast<std::size_t>(std::floor(t_max / dt + 0.5));
  const std::size_t expected_samples = total_steps / sample_every + 1;
  traj.t.reserve(expected_samples);
  traj.rho.assign(N, {});
  for (auto& v : traj.rho) v.reserve(expected_samples);
  if (params.closure == Closure::DynamicBath) traj.bath.reserve(expected_samples);

  std::vector<double> rho = initial.rho;
  double B = initial.bath;

  CaputoState cs;
  caputo_init(cs, params);

  traj.t.push_back(0.0);
  for (std::size_t i = 0; i < N; ++i) traj.rho[i].push_back(rho[i]);
  if (params.closure == Closure::DynamicBath) traj.bath.push_back(B);

  std::size_t clamp_count = 0;

  if (params.D_noise == 0.0) {
    for (std::size_t step = 1; step <= total_steps; ++step) {
      rk4_step(params, rho, B, cs, dt, clamp_count);
      if (!finite_all(rho) || (params.closure == Closure::DynamicBath && !std::isfinite(B))) break;
      if (step % sample_every == 0) {
        traj.t.push_back(static_cast<double>(step) * dt);
        for (std::size_t i = 0; i < N; ++i) traj.rho[i].push_back(rho[i]);
        if (params.closure == Closure::DynamicBath) traj.bath.push_back(B);
      }
    }
  } else {
    detail::BoxMuller rng(params.seed);
    const double sigma = std::sqrt(2.0 * params.D_noise);
    const double sqrt_dt = std::sqrt(dt);
    for (std::size_t step = 1; step <= total_steps; ++step) {
      em_step(params, rho, B, cs, dt, rng, sigma, sqrt_dt, clamp_count);
      if (!finite_all(rho) || (params.closure == Closure::DynamicBath && !std::isfinite(B))) break;
      if (step % sample_every == 0) {
        traj.t.push_back(static_cast<double>(step) * dt);
        for (std::size_t i = 0; i < N; ++i) traj.rho[i].push_back(rho[i]);
        if (params.closure == Closure::DynamicBath) traj.bath.push_back(B);
      }
    }
  }

  traj.clamp_events = clamp_count;
  return traj;
}

std::vector<NModeTrajectory> ensemble_n(NModeState initial,
                                        NModeParameters params,
                                        double t_max,
                                        double dt,
                                        std::size_t N_trajectories,
                                        std::size_t sample_every) {
  std::vector<NModeTrajectory> out(N_trajectories);
  const std::uint64_t base_seed = params.seed;
#if defined(MPA_SOLVER_OPENMP) && defined(_OPENMP)
  #pragma omp parallel for schedule(static)
#endif
  for (long long i = 0; i < static_cast<long long>(N_trajectories); ++i) {
    NModeParameters local = params;
    local.seed = base_seed + static_cast<std::uint64_t>(i);
    out[static_cast<std::size_t>(i)] = integrate_n(initial, local, t_max, dt, sample_every);
  }
  return out;
}

}  // namespace mpa::solver
