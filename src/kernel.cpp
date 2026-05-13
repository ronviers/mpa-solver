// src/kernel.cpp
//
// Translation unit holding internal kernel helpers. The drift functions live
// in the header as inline so the integrator translation units can inline them
// inside their hot loops; this file exists so the library has at least one
// source file that pulls the internal headers and so the kernel TU has a
// stable home for future closure additions (DynamicBath at v0.1, Caputo at
// v0.2 — both will need state that doesn't belong in headers).

#include "mpa_solver/kernel.hpp"

namespace mpa::solver::detail {

// Reserved. Currently the Lamb closure is fully inline in the header.

}  // namespace mpa::solver::detail
