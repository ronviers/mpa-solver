// bindings/wasm/glue.cpp
//
// Embind glue exposing the v0 + v2 public surface to JavaScript. Builds only
// under the Emscripten toolchain. The wrapper.js in this directory hides the
// embind handle cleanup so consumers see plain JS arrays / typed arrays.

#include <emscripten/bind.h>
#include <emscripten/val.h>

#include <string>
#include <vector>

#include "mpa_solver/integrate.hpp"
#include "mpa_solver/linearization.hpp"
#include "mpa_solver/observables.hpp"
#include "mpa_solver/types.hpp"
#include "mpa_solver/version.hpp"

using namespace emscripten;
using namespace mpa::solver;

namespace {

val vec_to_f64(const std::vector<double>& v) {
  return val(typed_memory_view(v.size(), v.data())).call<val>("slice");
}

val trajectory_to_js(const Trajectory& tr) {
  val obj = val::object();
  obj.set("t",     vec_to_f64(tr.t));
  obj.set("rho_A", vec_to_f64(tr.rho_A));
  obj.set("rho_B", vec_to_f64(tr.rho_B));
  obj.set("clamp_events", static_cast<unsigned>(tr.clamp_events));
  return obj;
}

val nmode_trajectory_to_js(const NModeTrajectory& tr) {
  val obj = val::object();
  obj.set("t", vec_to_f64(tr.t));
  val rho_arr = val::array();
  for (std::size_t i = 0; i < tr.rho.size(); ++i) {
    rho_arr.set(static_cast<unsigned>(i), vec_to_f64(tr.rho[i]));
  }
  obj.set("rho", rho_arr);
  if (!tr.bath.empty()) obj.set("bath", vec_to_f64(tr.bath));
  obj.set("clamp_events", static_cast<unsigned>(tr.clamp_events));
  return obj;
}

val js_integrate(State initial, Parameters params,
                 double t_max, double dt, unsigned sample_every) {
  return trajectory_to_js(
      integrate(initial, params, t_max, dt, static_cast<std::size_t>(sample_every)));
}

val js_ensemble(State initial, Parameters params,
                double t_max, double dt, unsigned N, unsigned sample_every) {
  auto trajs = ensemble(initial, params, t_max, dt,
                        static_cast<std::size_t>(N),
                        static_cast<std::size_t>(sample_every));
  val arr = val::array();
  for (std::size_t i = 0; i < trajs.size(); ++i) {
    arr.set(static_cast<unsigned>(i), trajectory_to_js(trajs[i]));
  }
  return arr;
}

// N-mode helpers: convert nested JS arrays to/from NModeParameters/State.
//
// JS object shape expected:
//   { G0: [..N..], L: [..N..], gamma: [[..N..], [..N..], ..], rho_sat: [..N..],
//     D_noise: number, closure: "Lamb"|"DynamicBath"|"Caputo",
//     sde_scheme: "EulerMaruyama"|"Milstein", seed: number,
//     gamma_B, B_inf, kappa: [..], beta_mem, tau_c, caputo_K }
NModeParameters nparams_from_js(const val& j) {
  NModeParameters p;
  const val G0 = j["G0"];
  const std::size_t N = G0["length"].as<std::size_t>();
  p.G0.resize(N); p.L.resize(N); p.gamma.assign(N, std::vector<double>(N, 0.0));
  for (std::size_t i = 0; i < N; ++i) p.G0[i] = G0[static_cast<unsigned>(i)].as<double>();
  const val L = j["L"];
  for (std::size_t i = 0; i < N; ++i) p.L[i] = L[static_cast<unsigned>(i)].as<double>();
  const val gam = j["gamma"];
  for (std::size_t i = 0; i < N; ++i) {
    const val row = gam[static_cast<unsigned>(i)];
    for (std::size_t k = 0; k < N; ++k)
      p.gamma[i][k] = row[static_cast<unsigned>(k)].as<double>();
  }
  if (j["rho_sat"].as<bool>()) {
    const val rs = j["rho_sat"];
    const std::size_t M = rs["length"].as<std::size_t>();
    p.rho_sat.resize(M);
    for (std::size_t i = 0; i < M; ++i) p.rho_sat[i] = rs[static_cast<unsigned>(i)].as<double>();
  }
  if (j["D_noise"].as<bool>()) p.D_noise = j["D_noise"].as<double>();
  if (j["seed"].as<bool>())    p.seed    = static_cast<std::uint64_t>(j["seed"].as<double>());

  if (j["closure"].as<bool>()) {
    const std::string c = j["closure"].as<std::string>();
    if      (c == "DynamicBath") p.closure = Closure::DynamicBath;
    else if (c == "Caputo")      p.closure = Closure::Caputo;
    else                          p.closure = Closure::Lamb;
  }
  if (j["sde_scheme"].as<bool>()) {
    const std::string s = j["sde_scheme"].as<std::string>();
    p.sde_scheme = (s == "EulerMaruyama") ? SDEScheme::EulerMaruyama : SDEScheme::Milstein;
  }
  if (j["gamma_B"].as<bool>()) p.gamma_B = j["gamma_B"].as<double>();
  if (j["B_inf"].as<bool>())   p.B_inf   = j["B_inf"].as<double>();
  if (j["kappa"].as<bool>()) {
    const val k = j["kappa"];
    const std::size_t M = k["length"].as<std::size_t>();
    p.kappa.resize(M);
    for (std::size_t i = 0; i < M; ++i) p.kappa[i] = k[static_cast<unsigned>(i)].as<double>();
  }
  if (j["beta_mem"].as<bool>()) p.beta_mem = j["beta_mem"].as<double>();
  if (j["tau_c"].as<bool>())    p.tau_c    = j["tau_c"].as<double>();
  if (j["caputo_K"].as<bool>()) p.caputo_K = static_cast<std::size_t>(j["caputo_K"].as<double>());
  return p;
}

NModeState nstate_from_js(const val& j) {
  NModeState s;
  const val r = j["rho"];
  const std::size_t N = r["length"].as<std::size_t>();
  s.rho.resize(N);
  for (std::size_t i = 0; i < N; ++i) s.rho[i] = r[static_cast<unsigned>(i)].as<double>();
  if (j["bath"].as<bool>()) s.bath = j["bath"].as<double>();
  return s;
}

val js_integrate_n(val state_js, val params_js,
                   double t_max, double dt, unsigned sample_every) {
  NModeParameters p = nparams_from_js(params_js);
  NModeState s = nstate_from_js(state_js);
  return nmode_trajectory_to_js(integrate_n(s, p, t_max, dt, sample_every));
}

val js_ensemble_n(val state_js, val params_js,
                  double t_max, double dt, unsigned N, unsigned sample_every) {
  NModeParameters p = nparams_from_js(params_js);
  NModeState s = nstate_from_js(state_js);
  auto trajs = ensemble_n(s, p, t_max, dt, N, sample_every);
  val arr = val::array();
  for (std::size_t i = 0; i < trajs.size(); ++i) {
    arr.set(static_cast<unsigned>(i), nmode_trajectory_to_js(trajs[i]));
  }
  return arr;
}

// ----- observables -----

// JS-side correlator wrapper: accepts an array of trajectory-objects
// (the same shape we return). We rebuild a std::vector<Trajectory> from it.
std::vector<Trajectory> traj_array_from_js(const val& arr) {
  std::vector<Trajectory> out;
  const std::size_t n = arr["length"].as<std::size_t>();
  out.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    const val tr = arr[static_cast<unsigned>(i)];
    const val t  = tr["t"], a = tr["rho_A"], b = tr["rho_B"];
    const std::size_t T = t["length"].as<std::size_t>();
    out[i].t.resize(T); out[i].rho_A.resize(T); out[i].rho_B.resize(T);
    for (std::size_t k = 0; k < T; ++k) {
      out[i].t[k]     = t[static_cast<unsigned>(k)].as<double>();
      out[i].rho_A[k] = a[static_cast<unsigned>(k)].as<double>();
      out[i].rho_B[k] = b[static_cast<unsigned>(k)].as<double>();
    }
  }
  return out;
}

val js_correlator(val ens_js, unsigned equilibration, unsigned n_tau) {
  auto ens = traj_array_from_js(ens_js);
  Correlator c = correlator(ens, equilibration, n_tau);
  val o = val::object();
  o.set("tau",    vec_to_f64(c.tau));
  o.set("C_AA",   vec_to_f64(c.C_AA));
  o.set("C_BB",   vec_to_f64(c.C_BB));
  o.set("C_AB",   vec_to_f64(c.C_AB));
  o.set("mean_A", c.mean_A);
  o.set("mean_B", c.mean_B);
  return o;
}

val js_response_direct(State initial, Parameters params,
                       double t_max, double dt,
                       unsigned equilibration, unsigned n_tau,
                       unsigned n_trajectories, double pert) {
  Response r = response_direct(initial, params, t_max, dt,
                               equilibration, n_tau, n_trajectories, pert);
  val o = val::object();
  o.set("tau",    vec_to_f64(r.tau));
  o.set("chi_AA", vec_to_f64(r.chi_AA));
  o.set("chi_BB", vec_to_f64(r.chi_BB));
  o.set("perturbation_amplitude", r.perturbation_amplitude);
  return o;
}

val js_gfdr_locus(val corr_js, val resp_js) {
  Correlator c;
  c.tau = std::vector<double>(); c.C_AA = std::vector<double>(); c.C_BB = std::vector<double>();
  const val ct = corr_js["tau"], ca = corr_js["C_AA"], cb = corr_js["C_BB"];
  const std::size_t T = ct["length"].as<std::size_t>();
  c.tau.resize(T); c.C_AA.resize(T); c.C_BB.resize(T);
  for (std::size_t i = 0; i < T; ++i) {
    c.tau[i]  = ct[static_cast<unsigned>(i)].as<double>();
    c.C_AA[i] = ca[static_cast<unsigned>(i)].as<double>();
    c.C_BB[i] = cb[static_cast<unsigned>(i)].as<double>();
  }
  Response r;
  const val rt = resp_js["tau"], ra = resp_js["chi_AA"], rb = resp_js["chi_BB"];
  const std::size_t R = rt["length"].as<std::size_t>();
  r.tau.resize(R); r.chi_AA.resize(R); r.chi_BB.resize(R);
  for (std::size_t i = 0; i < R; ++i) {
    r.tau[i]    = rt[static_cast<unsigned>(i)].as<double>();
    r.chi_AA[i] = ra[static_cast<unsigned>(i)].as<double>();
    r.chi_BB[i] = rb[static_cast<unsigned>(i)].as<double>();
  }
  GFDRLocus loc = gfdr_locus(c, r);
  val o = val::object();
  o.set("tau",     vec_to_f64(loc.tau));
  o.set("delta_C", vec_to_f64(loc.delta_C));
  o.set("chi",     vec_to_f64(loc.chi));
  return o;
}

val js_fit_invariants(val locus_js) {
  GFDRLocus loc;
  const val t = locus_js["tau"], d = locus_js["delta_C"], c = locus_js["chi"];
  const std::size_t T = t["length"].as<std::size_t>();
  loc.tau.resize(T); loc.delta_C.resize(T); loc.chi.resize(T);
  for (std::size_t i = 0; i < T; ++i) {
    loc.tau[i]     = t[static_cast<unsigned>(i)].as<double>();
    loc.delta_C[i] = d[static_cast<unsigned>(i)].as<double>();
    loc.chi[i]     = c[static_cast<unsigned>(i)].as<double>();
  }
  GFDRInvariants inv = fit_invariants(loc);
  val o = val::object();
  o.set("X_c",            inv.X_c);
  o.set("X_r",            inv.X_r);
  o.set("alpha_s",        inv.alpha_s);
  o.set("P_s",            inv.P_s);
  o.set("N_f",            inv.N_f);
  o.set("fitted_regime",  inv.fitted_regime);
  o.set("fit_confidence", inv.fit_confidence);
  return o;
}

val js_linearize(State state, Parameters params) {
  Spectrum s = linearize(state, params);
  val eig = val::array();
  for (std::size_t i = 0; i < s.eigenvalues.size(); ++i) {
    val e = val::object();
    e.set("real", s.eigenvalues[i].real());
    e.set("imag", s.eigenvalues[i].imag());
    eig.set(static_cast<unsigned>(i), e);
  }
  val o = val::object();
  o.set("eigenvalues", eig);
  o.set("zeta",        s.zeta);
  o.set("omega_RO",    s.omega_RO);
  o.set("gamma_RO",    s.gamma_RO);
  o.set("Q",           s.Q);
  return o;
}

std::string js_version() { return std::string(version_string()); }

}  // namespace

EMSCRIPTEN_BINDINGS(mpa_solver_module) {
  enum_<Closure>("Closure")
    .value("Lamb",        Closure::Lamb)
    .value("DynamicBath", Closure::DynamicBath)
    .value("Caputo",      Closure::Caputo);

  enum_<SDEScheme>("SDEScheme")
    .value("EulerMaruyama", SDEScheme::EulerMaruyama)
    .value("Milstein",      SDEScheme::Milstein);

  value_object<State>("State")
    .field("rho_A", &State::rho_A)
    .field("rho_B", &State::rho_B);

  value_object<Parameters>("Parameters")
    .field("G0_A",       &Parameters::G0_A)
    .field("G0_B",       &Parameters::G0_B)
    .field("L_A",        &Parameters::L_A)
    .field("L_B",        &Parameters::L_B)
    .field("gamma_AB",   &Parameters::gamma_AB)
    .field("gamma_BA",   &Parameters::gamma_BA)
    .field("reciprocal", &Parameters::reciprocal)
    .field("rho_sat",    &Parameters::rho_sat)
    .field("D_noise",    &Parameters::D_noise)
    .field("closure",    &Parameters::closure)
    .field("sde_scheme", &Parameters::sde_scheme)
    .field("gamma_B",    &Parameters::gamma_B)
    .field("B_inf",      &Parameters::B_inf)
    .field("beta_mem",   &Parameters::beta_mem)
    .field("tau_c",      &Parameters::tau_c)
    .field("seed",       &Parameters::seed);

  // v0 surface
  function("integrate", &js_integrate);
  function("ensemble",  &js_ensemble);
  function("version",   &js_version);

  // v2 surface
  function("integrate_n", &js_integrate_n);
  function("ensemble_n",  &js_ensemble_n);
  function("correlator",        &js_correlator);
  function("response_direct",   &js_response_direct);
  function("gfdr_locus",        &js_gfdr_locus);
  function("fit_invariants",    &js_fit_invariants);
  function("linearize",         &js_linearize);
}
