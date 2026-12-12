/* Copyright 2022-2026 The ImpactX Community
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#include "pyImpactX.H"

#include <ImpactX.H>
#include <elements/All.H>
#include <envelope/EnvelopeMatch.H>

#ifndef PYIMPACTX_VERSION_INFO
#   include <ImpactXVersion.H>
#endif

#define STRINGIFY(x) #x
#define MACRO_STRINGIFY(x) STRINGIFY(x)

namespace py = pybind11;
using namespace impactx;


// forward declarations of exposed classes
void init_Config(py::module&);
void init_distribution(py::module&);
void init_elements(py::module&);
void init_flatten_rho(py::module& m);
void init_ImpactX(py::module&);
void init_impactxparticlecontainer(py::module&);
void init_refparticle(py::module&);
void init_transformation(py::module&);
void init_wakeconvolution(py::module& m);

PYBIND11_MODULE(impactx_pybind, m) {
    // make sure AMReX types are known
    auto amr = py::module::import("amrex.space3d");

    m.doc() = R"pbdoc(
            impactx_pybind
            --------------
            .. currentmodule:: impactx_pybind

            .. autosummary::
               :toctree: _generate
               ImpactX
               distribution
               elements
    )pbdoc";

    // note: order from parent to child classes
    init_refparticle(m);
    init_distribution(m);
    init_impactxparticlecontainer(m);
    init_elements(m);
    init_transformation(m);
    init_wakeconvolution(m);
    init_ImpactX(m);
    init_Config(m);
    init_flatten_rho(m);

    m.def("envelope_match_fodo", &envelope_match_fodo,
          py::arg("sim"), py::arg("q1_k"), py::arg("q2_k"), py::arg("mode") = "backward",
          "Periodic-envelope matching error of the space-charge FODO cell at the quadrupole "
          "strengths q1_k and q2_k, from sim's initial envelope, and its gradient: mode "
          "'backward' (clad, reverse mode), 'forward' (clad, forward mode) or "
          "'gradient-free' (error only).  Returns the keys 'error', 'derror_dq1_k' and "
          "'derror_dq2_k'."
    );

    // expose our amrex module
    m.attr("amr") = amr;

    // API runtime version
    //   note PEP-440 syntax: x.y.zaN but x.y.z.devN
#ifdef PYIMPACTX_VERSION_INFO
    m.attr("__version__") = MACRO_STRINGIFY(PYIMPACTX_VERSION_INFO);
#else
    // note: not necessarily PEP-440 compliant
    m.attr("__version__") = IMPACTX_VERSION;
#endif

    // authors
    m.attr("__author__") =
        "Axel Huebl, Chad Mitchell, Ryan Sandberg, Marco Garten, Ji Qiang, et al.";

    // API runtime build-time feature variants
    // m.attr("variants") = impactx::getVariants();
    // TODO allow to query runtime versions of all dependencies

    // license SPDX identifier
    m.attr("__license__") = "BSD-3-Clause-LBNL";

    // TODO broken numpy if not at least v1.15.0: raise warning
    // auto numpy = py::module::import("numpy");
    // auto npversion = numpy.attr("__version__");
    // std::cout << "numpy version: " << py::str(npversion) << std::endl;
}
