/* Copyright 2022-2026 The ImpactX Community
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#include "pyImpactX.H"

#include <ImpactX.H>
#include <elements/All.H>

#ifndef PYIMPACTX_VERSION_INFO
#   include <ImpactXVersion.H>
#endif

#define STRINGIFY(x) #x
#define MACRO_STRINGIFY(x) STRINGIFY(x)

using namespace impactx;


// forward declarations of exposed classes
void init_Config(nb::module_&);
void init_distribution(nb::module_&);
void init_elements(nb::module_&);
void init_flatten_rho(nb::module_& m);
void init_ImpactX(nb::module_&);
void init_impactxparticlecontainer(nb::module_&);
void init_refparticle(nb::module_&);
void init_transformation(nb::module_&);
void init_wakeconvolution(nb::module_& m);

NB_MODULE(impactx_pybind, m) {
    // make sure AMReX types are known
    auto amr = nb::module_::import_("amrex.space3d");

    // nanobind shares types only between modules that were built with the same Python ABI, a
    // compatible nanobind version and C++ standard library. Otherwise, it would abort the
    // Python interpreter below.
    if (!nb::type<amrex::IntVect>().is_valid()) {
        throw nb::import_error(
            "The installed pyAMReX (amrex) was built with an incompatible Python ABI, version of "
            "nanobind or C++ standard library. Build pyAMReX and ImpactX with the same "
            "pyAMReX_PYTHON_ABI and ImpactX_PYTHON_ABI, nanobind version and compiler."
        );
    }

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
    // auto numpy = nb::module_::import_("numpy");
    // auto npversion = numpy.attr("__version__");
    // std::cout << "numpy version: " << nb::str(npversion).c_str() << std::endl;
}
