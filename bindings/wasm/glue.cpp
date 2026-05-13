// bindings/wasm/glue.cpp
//
// Embind glue exposing the mpa::solver public API to JavaScript. Builds only
// under the Emscripten toolchain. The wrapper.js in this directory hides the
// embind handle cleanup so consumers see plain JS arrays.

#include <emscripten/bind.h>
#include <emscripten/val.h>

#include <string>

#include "mpa_solver/integrate.hpp"
#include "mpa_solver/types.hpp"
#include "mpa_solver/version.hpp"

using namespace emscripten;
using namespace mpa::solver;

namespace {

// Convert std::vector<double> to a JS Float64Array via embind's typed-array
// path. Avoids the consumer having to walk an embind vector handle.
val vec_to_f64(const std::vector<double>& v) {
  return val(typed_memory_view(v.size(), v.data())).call<val>("slice");
}

val trajectory_to_js(const Trajectory& tr) {
  val obj = val::object();
  obj.set("t",     vec_to_f64(tr.t));
  obj.set("rho_A", vec_to_f64(tr.rho_A));
  obj.set("rho_B", vec_to_f64(tr.rho_B));
  return obj;
}

val js_integrate(State initial,
                 Parameters params,
                 double t_max,
                 double dt,
                 unsigned sample_every) {
  Trajectory tr = integrate(initial, params, t_max, dt,
                            static_cast<std::size_t>(sample_every));
  return trajectory_to_js(tr);
}

val js_ensemble(State initial,
                Parameters params,
                double t_max,
                double dt,
                unsigned N,
                unsigned sample_every) {
  auto trajs = ensemble(initial, params, t_max, dt,
                        static_cast<std::size_t>(N),
                        static_cast<std::size_t>(sample_every));
  val arr = val::array();
  for (std::size_t i = 0; i < trajs.size(); ++i) {
    arr.set(static_cast<unsigned>(i), trajectory_to_js(trajs[i]));
  }
  return arr;
}

std::string js_version() { return std::string(version_string()); }

}  // namespace

EMSCRIPTEN_BINDINGS(mpa_solver_module) {
  enum_<Closure>("Closure")
    .value("Lamb", Closure::Lamb);

  value_object<State>("State")
    .field("rho_A", &State::rho_A)
    .field("rho_B", &State::rho_B);

  value_object<Parameters>("Parameters")
    .field("G0_A",     &Parameters::G0_A)
    .field("G0_B",     &Parameters::G0_B)
    .field("L_A",      &Parameters::L_A)
    .field("L_B",      &Parameters::L_B)
    .field("gamma_AB", &Parameters::gamma_AB)
    .field("rho_sat",  &Parameters::rho_sat)
    .field("D_noise",  &Parameters::D_noise)
    .field("closure",  &Parameters::closure)
    // emscripten value_object surfaces uint64 as a JS number; precision is
    // sufficient for seeds up to 2^53.
    .field("seed",     &Parameters::seed);

  function("integrate", &js_integrate);
  function("ensemble",  &js_ensemble);
  function("version",   &js_version);
}
