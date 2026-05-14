// src/linearization.cpp

#include <cmath>
#include <complex>

#include "mpa_solver/kernel.hpp"
#include "mpa_solver/linearization.hpp"

namespace mpa::solver {

namespace {

// Central-difference Jacobian of (drift_A, drift_B) at (rho_A, rho_B).
void jacobian_2mode(double rho_A, double rho_B, const Parameters& p, double h,
                    double& J_AA, double& J_AB, double& J_BA, double& J_BB) {
  auto dA = [&](double a, double b) { return detail::drift_A_lamb(a, b, p); };
  auto dB = [&](double a, double b) { return detail::drift_B_lamb(a, b, p); };

  J_AA = (dA(rho_A + h, rho_B) - dA(rho_A - h, rho_B)) / (2.0 * h);
  J_AB = (dA(rho_A, rho_B + h) - dA(rho_A, rho_B - h)) / (2.0 * h);
  J_BA = (dB(rho_A + h, rho_B) - dB(rho_A - h, rho_B)) / (2.0 * h);
  J_BB = (dB(rho_A, rho_B + h) - dB(rho_A, rho_B - h)) / (2.0 * h);
}

}  // namespace

Spectrum linearize(State state, Parameters params, double h) {
  // v2: linearization uses the Lamb drift functions (the v0 path). DynamicBath
  // and Caputo linearizations are v3 work; the framework's named stability
  // invariants (omega_RO, gamma_RO, zeta, Q) are defined against the Lamb
  // kernel anyway.
  double JAA = 0, JAB = 0, JBA = 0, JBB = 0;
  jacobian_2mode(state.rho_A, state.rho_B, params, h, JAA, JAB, JBA, JBB);

  // 2x2 eigenvalues analytically: tr/2 +- sqrt((tr/2)^2 - det)
  const double tr  = JAA + JBB;
  const double det = JAA * JBB - JAB * JBA;
  const double disc = (tr * tr) / 4.0 - det;

  Spectrum s;
  s.eigenvalues.resize(2);
  if (disc >= 0.0) {
    const double r = std::sqrt(disc);
    s.eigenvalues[0] = std::complex<double>(tr / 2.0 + r, 0.0);
    s.eigenvalues[1] = std::complex<double>(tr / 2.0 - r, 0.0);
  } else {
    const double imag = std::sqrt(-disc);
    s.eigenvalues[0] = std::complex<double>(tr / 2.0,  imag);
    s.eigenvalues[1] = std::complex<double>(tr / 2.0, -imag);
  }

  // Dominant pair: the eigenvalue with largest real part. For oscillatory
  // (complex) eigenvalues the framework's omega_RO is the imaginary part,
  // gamma_RO is -real (decay rate), zeta and Q follow.
  const std::complex<double> e = s.eigenvalues[0];
  s.gamma_RO = -e.real();
  s.omega_RO = std::abs(e.imag());

  // Damping coefficient: zeta = -real / |e| for a complex pair.
  const double mag = std::sqrt(e.real() * e.real() + e.imag() * e.imag());
  s.zeta = (mag > 0.0) ? (-e.real()) / mag : 0.0;

  // Headroom Q = omega_RO / (2 * gamma_RO). When the dominant eigenvalue has
  // non-negative real part the system is unstable at this point and the
  // framework's "Q" is undefined; our convention here returns 0.
  s.Q = (s.gamma_RO > 0.0) ? s.omega_RO / (2.0 * s.gamma_RO) : 0.0;
  return s;
}

}  // namespace mpa::solver
