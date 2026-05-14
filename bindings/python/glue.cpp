// bindings/python/glue.cpp
//
// pybind11 glue exposing the v0 + v2 public surface to Python. Returns NumPy
// arrays for every numeric sequence so downstream pandas/scipy interop is
// zero-copy where possible.

#include <pybind11/complex.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <complex>
#include <cstdint>
#include <vector>

#include "mpa_solver/integrate.hpp"
#include "mpa_solver/linearization.hpp"
#include "mpa_solver/observables.hpp"
#include "mpa_solver/types.hpp"
#include "mpa_solver/version.hpp"

namespace py = pybind11;
using namespace mpa::solver;

namespace {

py::array_t<double> to_np(const std::vector<double>& v) {
  py::array_t<double> out(static_cast<py::ssize_t>(v.size()));
  std::memcpy(out.mutable_data(), v.data(), v.size() * sizeof(double));
  return out;
}

py::dict trajectory_to_py(const Trajectory& tr) {
  py::dict d;
  d["t"]            = to_np(tr.t);
  d["rho_A"]        = to_np(tr.rho_A);
  d["rho_B"]        = to_np(tr.rho_B);
  d["clamp_events"] = tr.clamp_events;
  return d;
}

py::dict nmode_trajectory_to_py(const NModeTrajectory& tr) {
  py::dict d;
  d["t"] = to_np(tr.t);
  py::list rows;
  for (const auto& r : tr.rho) rows.append(to_np(r));
  d["rho"] = rows;
  if (!tr.bath.empty()) d["bath"] = to_np(tr.bath);
  d["clamp_events"] = tr.clamp_events;
  return d;
}

}  // namespace

PYBIND11_MODULE(mpa_solver, m) {
  m.doc() = "MPA universal two-mode kernel solver — v2";
  m.def("version", []() { return std::string(version_string()); });

  py::enum_<Closure>(m, "Closure")
    .value("Lamb",        Closure::Lamb)
    .value("DynamicBath", Closure::DynamicBath)
    .value("Caputo",      Closure::Caputo);

  py::enum_<SDEScheme>(m, "SDEScheme")
    .value("EulerMaruyama", SDEScheme::EulerMaruyama)
    .value("Milstein",      SDEScheme::Milstein);

  py::class_<State>(m, "State")
    .def(py::init<>())
    .def_readwrite("rho_A", &State::rho_A)
    .def_readwrite("rho_B", &State::rho_B);

  py::class_<Parameters>(m, "Parameters")
    .def(py::init<>())
    .def_readwrite("G0_A",       &Parameters::G0_A)
    .def_readwrite("G0_B",       &Parameters::G0_B)
    .def_readwrite("L_A",        &Parameters::L_A)
    .def_readwrite("L_B",        &Parameters::L_B)
    .def_readwrite("gamma_AB",   &Parameters::gamma_AB)
    .def_readwrite("gamma_BA",   &Parameters::gamma_BA)
    .def_readwrite("reciprocal", &Parameters::reciprocal)
    .def_readwrite("rho_sat",    &Parameters::rho_sat)
    .def_readwrite("D_noise",    &Parameters::D_noise)
    .def_readwrite("closure",    &Parameters::closure)
    .def_readwrite("sde_scheme", &Parameters::sde_scheme)
    .def_readwrite("gamma_B",    &Parameters::gamma_B)
    .def_readwrite("B_inf",      &Parameters::B_inf)
    .def_readwrite("kappa",      &Parameters::kappa)
    .def_readwrite("beta_mem",   &Parameters::beta_mem)
    .def_readwrite("tau_c",      &Parameters::tau_c)
    .def_readwrite("caputo_K",   &Parameters::caputo_K)
    .def_readwrite("seed",       &Parameters::seed);

  py::class_<NModeState>(m, "NModeState")
    .def(py::init<>())
    .def_readwrite("rho",  &NModeState::rho)
    .def_readwrite("bath", &NModeState::bath);

  py::class_<NModeParameters>(m, "NModeParameters")
    .def(py::init<>())
    .def_readwrite("G0",         &NModeParameters::G0)
    .def_readwrite("L",          &NModeParameters::L)
    .def_readwrite("gamma",      &NModeParameters::gamma)
    .def_readwrite("rho_sat",    &NModeParameters::rho_sat)
    .def_readwrite("D_noise",    &NModeParameters::D_noise)
    .def_readwrite("closure",    &NModeParameters::closure)
    .def_readwrite("sde_scheme", &NModeParameters::sde_scheme)
    .def_readwrite("seed",       &NModeParameters::seed)
    .def_readwrite("gamma_B",    &NModeParameters::gamma_B)
    .def_readwrite("B_inf",      &NModeParameters::B_inf)
    .def_readwrite("kappa",      &NModeParameters::kappa)
    .def_readwrite("beta_mem",   &NModeParameters::beta_mem)
    .def_readwrite("tau_c",      &NModeParameters::tau_c)
    .def_readwrite("caputo_K",   &NModeParameters::caputo_K);

  // ----- v0 surface -----
  m.def("integrate",
        [](State s, Parameters p, double t_max, double dt, std::size_t every) {
          return trajectory_to_py(integrate(s, p, t_max, dt, every));
        },
        py::arg("state"), py::arg("params"),
        py::arg("t_max"), py::arg("dt"), py::arg("sample_every") = 1);

  m.def("ensemble",
        [](State s, Parameters p, double t_max, double dt,
           std::size_t N, std::size_t every) {
          auto trajs = ensemble(s, p, t_max, dt, N, every);
          py::list out;
          for (const auto& tr : trajs) out.append(trajectory_to_py(tr));
          return out;
        },
        py::arg("state"), py::arg("params"),
        py::arg("t_max"), py::arg("dt"),
        py::arg("N"), py::arg("sample_every") = 1);

  // ----- v2 surface -----
  m.def("integrate_n",
        [](NModeState s, NModeParameters p, double t_max, double dt, std::size_t every) {
          return nmode_trajectory_to_py(integrate_n(s, p, t_max, dt, every));
        },
        py::arg("state"), py::arg("params"),
        py::arg("t_max"), py::arg("dt"), py::arg("sample_every") = 1);

  m.def("ensemble_n",
        [](NModeState s, NModeParameters p, double t_max, double dt,
           std::size_t N, std::size_t every) {
          auto trajs = ensemble_n(s, p, t_max, dt, N, every);
          py::list out;
          for (const auto& tr : trajs) out.append(nmode_trajectory_to_py(tr));
          return out;
        },
        py::arg("state"), py::arg("params"),
        py::arg("t_max"), py::arg("dt"),
        py::arg("N"), py::arg("sample_every") = 1);

  m.def("correlator",
        [](py::list ens_py, std::size_t equilibration, std::size_t n_tau) {
          (void)0;  // tag binding signature
          std::vector<Trajectory> ens;
          for (auto h : ens_py) {
            py::dict d = h.cast<py::dict>();
            Trajectory tr;
            const auto t = d["t"].cast<py::array_t<double>>();
            const auto a = d["rho_A"].cast<py::array_t<double>>();
            const auto b = d["rho_B"].cast<py::array_t<double>>();
            tr.t.assign(t.data(), t.data() + t.size());
            tr.rho_A.assign(a.data(), a.data() + a.size());
            tr.rho_B.assign(b.data(), b.data() + b.size());
            ens.push_back(std::move(tr));
          }
          Correlator c = correlator(ens, equilibration, n_tau);
          py::dict d;
          d["tau"]    = to_np(c.tau);
          d["C_AA"]   = to_np(c.C_AA);
          d["C_BB"]   = to_np(c.C_BB);
          d["C_AB"]   = to_np(c.C_AB);
          d["mean_A"] = c.mean_A;
          d["mean_B"] = c.mean_B;
          return d;
        },
        py::arg("ensemble"),
        py::arg("equilibration"),
        py::arg("n_tau"));

  m.def("response_direct",
        [](State init, Parameters p, double t_max, double dt,
           std::size_t equilibration, std::size_t n_tau,
           std::size_t n_traj, double pert) {
          Response r = response_direct(init, p, t_max, dt, equilibration,
                                       n_tau, n_traj, pert);
          py::dict d;
          d["tau"]    = to_np(r.tau);
          d["chi_AA"] = to_np(r.chi_AA);
          d["chi_BB"] = to_np(r.chi_BB);
          d["perturbation_amplitude"] = r.perturbation_amplitude;
          return d;
        },
        py::arg("state"), py::arg("params"),
        py::arg("t_max"), py::arg("dt"),
        py::arg("equilibration_samples"), py::arg("n_tau"),
        py::arg("n_trajectories"), py::arg("perturbation_amplitude") = 1e-3);

  m.def("gfdr_locus",
        [](py::dict corr, py::dict resp) {
          (void)0;  // tag binding signature
          Correlator c;
          const auto ct = corr["tau"].cast<py::array_t<double>>();
          const auto ca = corr["C_AA"].cast<py::array_t<double>>();
          const auto cb = corr["C_BB"].cast<py::array_t<double>>();
          c.tau.assign(ct.data(), ct.data() + ct.size());
          c.C_AA.assign(ca.data(), ca.data() + ca.size());
          c.C_BB.assign(cb.data(), cb.data() + cb.size());
          Response r;
          const auto rt = resp["tau"].cast<py::array_t<double>>();
          const auto ra = resp["chi_AA"].cast<py::array_t<double>>();
          const auto rb = resp["chi_BB"].cast<py::array_t<double>>();
          r.tau.assign(rt.data(), rt.data() + rt.size());
          r.chi_AA.assign(ra.data(), ra.data() + ra.size());
          r.chi_BB.assign(rb.data(), rb.data() + rb.size());
          GFDRLocus loc = gfdr_locus(c, r);
          py::dict d;
          d["tau"]     = to_np(loc.tau);
          d["delta_C"] = to_np(loc.delta_C);
          d["chi"]     = to_np(loc.chi);
          return d;
        },
        py::arg("correlator"),
        py::arg("response"));

  m.def("fit_invariants",
        [](py::dict locus_py) {
          GFDRLocus l;
          const auto t = locus_py["tau"].cast<py::array_t<double>>();
          const auto d_ = locus_py["delta_C"].cast<py::array_t<double>>();
          const auto c = locus_py["chi"].cast<py::array_t<double>>();
          l.tau.assign(t.data(), t.data() + t.size());
          l.delta_C.assign(d_.data(), d_.data() + d_.size());
          l.chi.assign(c.data(), c.data() + c.size());
          GFDRInvariants inv = fit_invariants(l);
          py::dict d;
          d["X_c"]            = inv.X_c;
          d["X_r"]            = inv.X_r;
          d["alpha_s"]        = inv.alpha_s;
          d["P_s"]            = inv.P_s;
          d["N_f"]            = inv.N_f;
          d["fitted_regime"]  = inv.fitted_regime;
          d["fit_confidence"] = inv.fit_confidence;
          return d;
        },
        py::arg("locus"));

  m.def("linearize",
        [](State s, Parameters p, double h) {
          Spectrum sp = linearize(s, p, h);
          py::list eig;
          for (auto e : sp.eigenvalues) {
            py::dict d; d["real"] = e.real(); d["imag"] = e.imag();
            eig.append(d);
          }
          py::dict d;
          d["eigenvalues"] = eig;
          d["zeta"]        = sp.zeta;
          d["omega_RO"]    = sp.omega_RO;
          d["gamma_RO"]    = sp.gamma_RO;
          d["Q"]           = sp.Q;
          return d;
        },
        py::arg("state"), py::arg("params"), py::arg("h") = 1e-6);
}
