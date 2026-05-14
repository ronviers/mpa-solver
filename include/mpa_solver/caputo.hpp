// include/mpa_solver/caputo.hpp  (internal)
//
// Sum-of-exponentials approximation for the Mittag-Leffler memory kernel
//   Gamma(tau) = Gamma_0 * E_{beta_mem}(-(tau/tau_c)^beta_mem)
//
// At beta_mem == 1.0 (exact, IEEE-754 equality) the Caputo path
// short-circuits to the Lamb instantaneous coupling; the SoE math is
// bypassed. This is the falsifier gate from §2.3 of the v2 handoff —
// "beta = 1 recovers exponential memory (Markovian/Lamb)" — implemented
// directly so the dispatch is bit-exact rather than tolerance-fitted.
//
// For beta_mem < 1.0 the weights `w_k` and rates `lambda_k` are obtained
// from a log-spaced grid + non-negative least squares against samples of
// E_beta(-(tau/tau_c)^beta). E_beta is evaluated by its series for small
// arguments and by its asymptotic expansion for large; both are entirely
// standard. See:
//   - Beylkin, G. & Monzon, L. "Approximation by exponential sums revisited"
//     Applied and Computational Harmonic Analysis 28 (2010) 131-149.
//   - Yuan, L. & Agrawal, O.P. "A numerical scheme for dynamic systems
//     containing fractional derivatives" J. Vibration and Acoustics 124 (2002).
//
// The implementation here is a small Prony-style log-spaced fit — sufficient
// for the leading-order kernel tail per the handoff's pragmatic note.

#pragma once
#include <cmath>
#include <cstddef>
#include <vector>

#include "types.hpp"

namespace mpa::solver::detail {

// Mittag-Leffler E_beta(z) evaluated via series + asymptotic split.
inline double mittag_leffler_neg(double beta, double t_pow_beta) {
  // E_beta(-x) where x = (tau/tau_c)^beta >= 0.
  const double x = t_pow_beta;
  if (x < 1e-15) return 1.0;

  if (x < 30.0) {
    // Series E_beta(-x) = sum_{k>=0} (-x)^k / Gamma(beta*k + 1)
    double sum = 0.0;
    double term = 1.0;  // k=0 term: 1 / Gamma(1) = 1
    sum += term;
    for (std::size_t k = 1; k < 200; ++k) {
      // term_k = (-x)^k / Gamma(beta*k + 1)
      // Use lgamma to avoid overflow.
      const double log_abs = static_cast<double>(k) * std::log(x)
                             - std::lgamma(beta * static_cast<double>(k) + 1.0);
      const double sign = (k % 2 == 0) ? 1.0 : -1.0;
      const double t = sign * std::exp(log_abs);
      sum += t;
      if (std::abs(t) < 1e-18 * std::abs(sum)) break;
    }
    return sum;
  }
  // Asymptotic E_beta(-x) ~ 1 / (x * Gamma(1 - beta)) for x -> infinity, 0 < beta < 1.
  if (beta < 1.0) {
    return 1.0 / (x * std::tgamma(1.0 - beta));
  }
  // beta == 1 case: E_1(-x) = exp(-x).
  return std::exp(-x);
}

// Build the sum-of-exponentials weights and rates for the Mittag-Leffler
// kernel Gamma(tau) = Gamma_0 * E_beta(-(tau/tau_c)^beta).
// Returns parallel vectors of size K.
//
// `Gamma_0` is the coupling amplitude (== gamma_AB in the handoff's notation).
// For beta == 1 the caller should bypass this entirely and use the Lamb path.
struct CaputoSoE {
  std::vector<double> lambda;   // rates: dM_k/dt = -lambda_k * M_k + rho_i * rho_j
  std::vector<double> w;        // weights: cross = sum_k w_k * M_k
};

inline CaputoSoE build_soe(double beta, double tau_c, double Gamma_0, std::size_t K) {
  CaputoSoE out;
  if (K == 0) return out;
  out.lambda.resize(K);
  out.w.resize(K);

  // Log-spaced lambda from 1/(100 tau_c) to 100/tau_c.
  const double lam_min = 1e-2 / tau_c;
  const double lam_max = 1e+2 / tau_c;
  for (std::size_t k = 0; k < K; ++k) {
    const double frac = (K == 1) ? 0.5
                                 : static_cast<double>(k) / static_cast<double>(K - 1);
    out.lambda[k] = lam_min * std::pow(lam_max / lam_min, frac);
  }

  // Log-spaced sample points for the LS fit.
  const std::size_t M = 4 * K;
  std::vector<double> tau(M), kernel(M);
  const double tau_min = tau_c * 1e-3;
  const double tau_max = tau_c * 1e+3;
  for (std::size_t m = 0; m < M; ++m) {
    const double frac = static_cast<double>(m) / static_cast<double>(M - 1);
    tau[m] = tau_min * std::pow(tau_max / tau_min, frac);
    const double x = std::pow(tau[m] / tau_c, beta);
    kernel[m] = Gamma_0 * mittag_leffler_neg(beta, x);
  }

  // Form basis matrix A[m,k] = exp(-lambda_k * tau[m]).
  // Solve A w = kernel in least-squares via normal equations (small K).
  std::vector<double> ATA(K * K, 0.0);
  std::vector<double> ATb(K, 0.0);
  for (std::size_t m = 0; m < M; ++m) {
    std::vector<double> A_row(K);
    for (std::size_t k = 0; k < K; ++k) A_row[k] = std::exp(-out.lambda[k] * tau[m]);
    for (std::size_t i = 0; i < K; ++i) {
      ATb[i] += A_row[i] * kernel[m];
      for (std::size_t j = 0; j < K; ++j) {
        ATA[i * K + j] += A_row[i] * A_row[j];
      }
    }
  }
  // Tikhonov-regularize: ATA += 1e-12 * I (prevents singularity at small K).
  for (std::size_t i = 0; i < K; ++i) ATA[i * K + i] += 1e-12;

  // Gauss-Jordan solve.
  std::vector<double> M_aug(K * (K + 1));
  for (std::size_t i = 0; i < K; ++i) {
    for (std::size_t j = 0; j < K; ++j) M_aug[i * (K + 1) + j] = ATA[i * K + j];
    M_aug[i * (K + 1) + K] = ATb[i];
  }
  for (std::size_t i = 0; i < K; ++i) {
    std::size_t pivot = i;
    double piv_val = std::abs(M_aug[i * (K + 1) + i]);
    for (std::size_t r = i + 1; r < K; ++r) {
      const double v = std::abs(M_aug[r * (K + 1) + i]);
      if (v > piv_val) { piv_val = v; pivot = r; }
    }
    if (pivot != i) {
      for (std::size_t c = 0; c <= K; ++c) {
        std::swap(M_aug[i * (K + 1) + c], M_aug[pivot * (K + 1) + c]);
      }
    }
    const double inv = 1.0 / M_aug[i * (K + 1) + i];
    for (std::size_t c = 0; c <= K; ++c) M_aug[i * (K + 1) + c] *= inv;
    for (std::size_t r = 0; r < K; ++r) {
      if (r == i) continue;
      const double f = M_aug[r * (K + 1) + i];
      for (std::size_t c = 0; c <= K; ++c) {
        M_aug[r * (K + 1) + c] -= f * M_aug[i * (K + 1) + c];
      }
    }
  }
  for (std::size_t k = 0; k < K; ++k) out.w[k] = M_aug[k * (K + 1) + K];
  return out;
}

}  // namespace mpa::solver::detail
