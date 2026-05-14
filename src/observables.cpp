// src/observables.cpp

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <vector>

#include "mpa_solver/integrate.hpp"
#include "mpa_solver/observables.hpp"

namespace mpa::solver {

namespace {

// Direct time-domain correlator <(x(t) - mx) * (y(t+tau) - my)>.
double corr_one(const std::vector<double>& x,
                const std::vector<double>& y,
                double mx, double my,
                std::size_t from,
                std::size_t tau) {
  const std::size_t T = x.size();
  if (from + tau >= T) return 0.0;
  double s = 0.0;
  std::size_t n = 0;
  for (std::size_t t = from; t + tau < T; ++t) {
    s += (x[t] - mx) * (y[t + tau] - my);
    ++n;
  }
  return n ? s / static_cast<double>(n) : 0.0;
}

}  // namespace

Correlator correlator(const std::vector<Trajectory>& ensemble,
                      std::size_t equilibration_samples,
                      std::size_t n_tau) {
  Correlator out;
  if (ensemble.empty() || n_tau == 0) return out;

  // Ensemble means (over post-equilibration samples).
  double mA = 0.0, mB = 0.0;
  std::size_t total = 0;
  for (const auto& tr : ensemble) {
    if (tr.rho_A.size() <= equilibration_samples) continue;
    for (std::size_t i = equilibration_samples; i < tr.rho_A.size(); ++i) {
      mA += tr.rho_A[i];
      mB += tr.rho_B[i];
      ++total;
    }
  }
  if (total == 0) return out;
  mA /= static_cast<double>(total);
  mB /= static_cast<double>(total);
  out.mean_A = mA;
  out.mean_B = mB;

  out.tau.resize(n_tau);
  out.C_AA.assign(n_tau, 0.0);
  out.C_BB.assign(n_tau, 0.0);
  out.C_AB.assign(n_tau, 0.0);

  // Use the trajectory's sampling interval; assumed uniform.
  const auto& tt = ensemble.front().t;
  const double dt_sample = (tt.size() >= 2) ? (tt[1] - tt[0]) : 1.0;

  for (std::size_t k = 0; k < n_tau; ++k) {
    out.tau[k] = dt_sample * static_cast<double>(k);
    double aa = 0.0, bb = 0.0, ab = 0.0;
    std::size_t count = 0;
    for (const auto& tr : ensemble) {
      if (tr.rho_A.size() <= equilibration_samples + k) continue;
      aa += corr_one(tr.rho_A, tr.rho_A, mA, mA, equilibration_samples, k);
      bb += corr_one(tr.rho_B, tr.rho_B, mB, mB, equilibration_samples, k);
      ab += corr_one(tr.rho_A, tr.rho_B, mA, mB, equilibration_samples, k);
      ++count;
    }
    if (count) {
      out.C_AA[k] = aa / static_cast<double>(count);
      out.C_BB[k] = bb / static_cast<double>(count);
      out.C_AB[k] = ab / static_cast<double>(count);
    }
  }
  return out;
}

Response response_direct(State initial,
                         Parameters params,
                         double t_max,
                         double dt,
                         std::size_t equilibration_samples,
                         std::size_t n_tau,
                         std::size_t n_trajectories,
                         double perturbation_amplitude) {
  Response out;
  if (n_trajectories == 0 || n_tau == 0) return out;

  const std::uint64_t base_seed = params.seed;

  // Unperturbed ensemble.
  std::vector<Trajectory> ens_u(n_trajectories);
  for (std::size_t k = 0; k < n_trajectories; ++k) {
    params.seed = base_seed + k;
    ens_u[k] = integrate(initial, params, t_max, dt, 1);
  }

  // Perturbed ensemble: kick rho_A at t=0 by +epsilon (same seeds).
  State init_p = initial;
  init_p.rho_A += perturbation_amplitude;
  std::vector<Trajectory> ens_p(n_trajectories);
  for (std::size_t k = 0; k < n_trajectories; ++k) {
    params.seed = base_seed + k;
    ens_p[k] = integrate(init_p, params, t_max, dt, 1);
  }

  out.perturbation_amplitude = perturbation_amplitude;
  out.tau.resize(n_tau);
  out.chi_AA.assign(n_tau, 0.0);
  out.chi_BB.assign(n_tau, 0.0);

  const auto& tt = ens_u.front().t;
  const double dt_sample = (tt.size() >= 2) ? (tt[1] - tt[0]) : 1.0;

  for (std::size_t k = 0; k < n_tau; ++k) {
    const std::size_t idx = equilibration_samples + k;
    out.tau[k] = dt_sample * static_cast<double>(k);
    double da = 0.0, db = 0.0;
    std::size_t count = 0;
    for (std::size_t e = 0; e < n_trajectories; ++e) {
      if (ens_u[e].rho_A.size() <= idx) continue;
      if (ens_p[e].rho_A.size() <= idx) continue;
      da += ens_p[e].rho_A[idx] - ens_u[e].rho_A[idx];
      db += ens_p[e].rho_B[idx] - ens_u[e].rho_B[idx];
      ++count;
    }
    if (count) {
      out.chi_AA[k] = (da / static_cast<double>(count)) / perturbation_amplitude;
      out.chi_BB[k] = (db / static_cast<double>(count)) / perturbation_amplitude;
    }
  }
  return out;
}

GFDRLocus gfdr_locus(const Correlator& c, const Response& r) {
  GFDRLocus out;
  const std::size_t n = std::min(c.C_AA.size(), r.chi_AA.size());
  if (n == 0) return out;
  out.tau.assign(c.tau.begin(), c.tau.begin() + n);
  out.delta_C.assign(n, 0.0);
  out.chi.assign(n, 0.0);
  const double C0 = c.C_AA.front();
  for (std::size_t k = 0; k < n; ++k) {
    out.delta_C[k] = C0 - c.C_AA[k];
    out.chi[k]     = r.chi_AA[k];
  }
  return out;
}

namespace {

// Least-squares slope of y(x) over [lo, hi). Returns 0 if degenerate.
double ls_slope(const std::vector<double>& x,
                const std::vector<double>& y,
                std::size_t lo, std::size_t hi) {
  if (hi <= lo + 1) return 0.0;
  double sx = 0, sy = 0, sxx = 0, sxy = 0;
  double n = 0;
  for (std::size_t i = lo; i < hi; ++i) {
    sx += x[i]; sy += y[i];
    sxx += x[i] * x[i]; sxy += x[i] * y[i];
    n += 1.0;
  }
  const double denom = n * sxx - sx * sx;
  if (std::abs(denom) < 1e-30) return 0.0;
  return (n * sxy - sx * sy) / denom;
}

}  // namespace

GFDRInvariants fit_invariants(const GFDRLocus& locus) {
  GFDRInvariants inv;
  const std::size_t n = locus.tau.size();
  if (n < 4) {
    inv.fitted_regime = "insufficient_data";
    return inv;
  }

  // Window thresholds: early = first quarter, late = last quarter.
  const std::size_t early_lo = 1;
  const std::size_t early_hi = std::max<std::size_t>(early_lo + 2, n / 4);
  const std::size_t late_lo  = (3 * n) / 4;
  const std::size_t late_hi  = n;

  const double slope_early = ls_slope(locus.delta_C, locus.chi, early_lo, early_hi);
  const double slope_late  = ls_slope(locus.delta_C, locus.chi, late_lo,  late_hi);

  // N_f: fraction of (post-tau=0) window with chi < 0.
  std::size_t neg = 0, total = 0;
  for (std::size_t k = 1; k < n; ++k) {
    if (locus.chi[k] < 0.0) ++neg;
    ++total;
  }
  inv.N_f = total ? static_cast<double>(neg) / static_cast<double>(total) : 0.0;

  // X_c, X_r: late-tau chi / delta_C ratio.
  double xr_num = 0.0, xr_den = 0.0;
  for (std::size_t k = late_lo; k < late_hi; ++k) {
    xr_num += locus.chi[k];
    xr_den += locus.delta_C[k];
  }
  const double X_late = (std::abs(xr_den) > 1e-30) ? xr_num / xr_den : 0.0;
  inv.X_r = X_late;
  inv.X_c = X_late;

  // alpha_s, P_s: only meaningful in s-regime.
  inv.alpha_s = slope_late;
  // Plateau height: C(tau->large)/C(0). We use locus.delta_C = C0 - C(tau)
  // so C(tau->large)/C0 = 1 - delta_C[last]/C0. We don't store C0 here, but
  // delta_C[0] ~ 0 by construction; use the limit P_s = 1 - delta_C[last]/max(delta_C).
  // A bounded plateau implies delta_C saturates.
  double max_dC = 0.0;
  for (double v : locus.delta_C) if (v > max_dC) max_dC = v;
  const double dC_end = locus.delta_C.back();
  inv.P_s = (max_dC > 1e-30) ? std::max(0.0, 1.0 - dC_end / max_dC) : 0.0;

  // Regime classification (heuristic; consumer can re-classify):
  // - k_frust: chi negative for an appreciable window (>= 10%).
  // - r-regime: late slope ~ 1.
  // - c-regime: late ratio ~ 0.
  // - s-regime: in between.
  const double X_for_label = X_late;
  if (inv.N_f >= 0.10) {
    inv.fitted_regime = "k_frust";
    inv.fit_confidence = inv.N_f;
  } else if (std::abs(X_for_label - 1.0) < 0.15) {
    inv.fitted_regime = "r";
    inv.fit_confidence = 1.0 - std::abs(X_for_label - 1.0) / 0.15;
  } else if (std::abs(X_for_label) < 0.15) {
    inv.fitted_regime = "c";
    inv.fit_confidence = 1.0 - std::abs(X_for_label) / 0.15;
  } else {
    inv.fitted_regime = "s";
    inv.fit_confidence = 0.5;
  }
  // Silence the early-slope-unused warning; keep for future use.
  (void)slope_early;
  return inv;
}

}  // namespace mpa::solver
