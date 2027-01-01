/* Copyright 2022-2026 The ImpactX Community
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#include "pyImpactX.H"

#include <diagnostics/ReducedBeamCharacteristics.H>
#include <particles/distribution/All.H>
#include <initialization/InitDistribution.H>

#include <AMReX.H>
#include <AMReX_REAL.H>

#include <variant>

using namespace impactx;


void init_distribution(nb::module_& m)
{
    nb::module_ const md = m.def_submodule(
        "distribution",
        "Particle beam distributions in ImpactX"
    );

    nb::class_<distribution::Gaussian>(md, "Gaussian")
        .def(nb::init<
                amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                amrex::ParticleReal, amrex::ParticleReal,
                amrex::ParticleReal, amrex::ParticleReal,
                amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal
             >(),
             nb::kw_only(),
             nb::arg("lambdaX"), nb::arg("lambdaY"), nb::arg("lambdaT"),
             nb::arg("lambdaPx"), nb::arg("lambdaPy"), nb::arg("lambdaPt"),
             nb::arg("muxpx")=0.0, nb::arg("muypy")=0.0, nb::arg("mutpt")=0.0,
             nb::arg("meanX")=0.0, nb::arg("meanY")=0.0, nb::arg("meanT")=0.0,
             nb::arg("meanPx")=0.0, nb::arg("meanPy")=0.0, nb::arg("meanPt")=0.0,
             nb::arg("dispX")=0.0, nb::arg("dispPx")=0.0,
             nb::arg("dispY")=0.0, nb::arg("dispPy")=0.0,
             nb::arg("cutX")=0.0, nb::arg("cutY")=0.0, nb::arg("cutT")=0.0,
             "A 6D Gaussian distribution"
        );

    nb::class_<distribution::Kurth4D>(md, "Kurth4D")
        .def(nb::init<
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal
         >(),
             nb::kw_only(),
             nb::arg("lambdaX"), nb::arg("lambdaY"), nb::arg("lambdaT"),
             nb::arg("lambdaPx"), nb::arg("lambdaPy"), nb::arg("lambdaPt"),
             nb::arg("muxpx")=0.0, nb::arg("muypy")=0.0, nb::arg("mutpt")=0.0,
             nb::arg("meanX")=0.0, nb::arg("meanY")=0.0, nb::arg("meanT")=0.0,
             nb::arg("meanPx")=0.0, nb::arg("meanPy")=0.0, nb::arg("meanPt")=0.0,
             nb::arg("dispX")=0.0, nb::arg("dispPx")=0.0,
             nb::arg("dispY")=0.0, nb::arg("dispPy")=0.0,
             "A 4D Kurth distribution transversely + a uniform distribution\n"
             "in t + a Gaussian distribution in pt"
        );

    nb::class_<distribution::Kurth6D>(md, "Kurth6D")
        .def(nb::init<
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal
             >(),
             nb::kw_only(),
             nb::arg("lambdaX"), nb::arg("lambdaY"), nb::arg("lambdaT"),
             nb::arg("lambdaPx"), nb::arg("lambdaPy"), nb::arg("lambdaPt"),
             nb::arg("muxpx")=0.0, nb::arg("muypy")=0.0, nb::arg("mutpt")=0.0,
             nb::arg("meanX")=0.0, nb::arg("meanY")=0.0, nb::arg("meanT")=0.0,
             nb::arg("meanPx")=0.0, nb::arg("meanPy")=0.0, nb::arg("meanPt")=0.0,
             nb::arg("dispX")=0.0, nb::arg("dispPx")=0.0,
             nb::arg("dispY")=0.0, nb::arg("dispPy")=0.0,
             "A 6D Kurth distribution\n\n"
             "R. Kurth, Quarterly of Applied Mathematics vol. 32, pp. 325-329 (1978)\n"
             "C. Mitchell, K. Hwang and R. D. Ryne, IPAC2021, WEPAB248 (2021)"
        );

    nb::class_<distribution::KVdist>(md, "KVdist")
        .def(nb::init<
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal
             >(),
             nb::kw_only(),
             nb::arg("lambdaX"), nb::arg("lambdaY"), nb::arg("lambdaT"),
             nb::arg("lambdaPx"), nb::arg("lambdaPy"), nb::arg("lambdaPt"),
             nb::arg("muxpx")=0.0, nb::arg("muypy")=0.0, nb::arg("mutpt")=0.0,
             nb::arg("meanX")=0.0, nb::arg("meanY")=0.0, nb::arg("meanT")=0.0,
             nb::arg("meanPx")=0.0, nb::arg("meanPy")=0.0, nb::arg("meanPt")=0.0,
             nb::arg("dispX")=0.0, nb::arg("dispPx")=0.0,
             nb::arg("dispY")=0.0, nb::arg("dispPy")=0.0,
             "A K-V distribution transversely + a uniform distribution\n"
             "in t + a Gaussian distribution in pt"
        );

    nb::class_<distribution::Empty>(md, "Empty")
        .def(nb::init<>(),
             "Sets all values to zero."
        );

    nb::class_<distribution::Semigaussian>(md, "Semigaussian")
        .def(nb::init<
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal
             >(),
             nb::kw_only(),
             nb::arg("lambdaX"), nb::arg("lambdaY"), nb::arg("lambdaT"),
             nb::arg("lambdaPx"), nb::arg("lambdaPy"), nb::arg("lambdaPt"),
             nb::arg("muxpx")=0.0, nb::arg("muypy")=0.0, nb::arg("mutpt")=0.0,
             nb::arg("meanX")=0.0, nb::arg("meanY")=0.0, nb::arg("meanT")=0.0,
             nb::arg("meanPx")=0.0, nb::arg("meanPy")=0.0, nb::arg("meanPt")=0.0,
             nb::arg("dispX")=0.0, nb::arg("dispPx")=0.0,
             nb::arg("dispY")=0.0, nb::arg("dispPy")=0.0,
             "A 6D Semi-Gaussian distribution (uniform in position, Gaussian in momentum)."
        );

    nb::class_<distribution::Thermal>(md, "Thermal")
        .def(nb::init<
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal
             >(),
             nb::kw_only(),
             nb::arg("k"), nb::arg("kT"), nb::arg("kT_halo"),
             nb::arg("normalize"), nb::arg("normalize_halo"),
             nb::arg("halo")=0.0,
             "A stationary thermal or bithermal distribution\n\n"
             "R. D. Ryne, J. Qiang, and A. Adelmann, in Proc. EPAC2004, pp. 1942-1944 (2004)"
        )
        .def("radial_cdf",
             &distribution::Thermal::radial_cdf,
             nb::arg("bunch_charge"), nb::arg("ref"),
             "Tabulated radial CDFs that the particle radius is sampled from, on uniform\n"
             "bins in radius: (r, core, halo), with the radius r in m in the beam rest\n"
             "frame. A population with zero weight is never sampled and its table is zero."
        );

    nb::class_<distribution::Triangle>(md, "Triangle")
        .def(nb::init<
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal
             >(),
             nb::kw_only(),
             nb::arg("lambdaX"), nb::arg("lambdaY"), nb::arg("lambdaT"),
             nb::arg("lambdaPx"), nb::arg("lambdaPy"), nb::arg("lambdaPt"),
             nb::arg("muxpx")=0.0, nb::arg("muypy")=0.0, nb::arg("mutpt")=0.0,
             nb::arg("meanX")=0.0, nb::arg("meanY")=0.0, nb::arg("meanT")=0.0,
             nb::arg("meanPx")=0.0, nb::arg("meanPy")=0.0, nb::arg("meanPt")=0.0,
             nb::arg("dispX")=0.0, nb::arg("dispPx")=0.0,
             nb::arg("dispY")=0.0, nb::arg("dispPy")=0.0,
             "A triangle distribution for laser-plasma acceleration related applications.\n\n"
             "A ramped, triangular current profile with a Gaussian energy spread (possibly correlated).\n"
             "The transverse distribution is a 4D waterbag."
        );

    nb::class_<distribution::Waterbag>(md, "Waterbag")
        .def(nb::init<
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal,
                 amrex::ParticleReal, amrex::ParticleReal
             >(),
             nb::kw_only(),
             nb::arg("lambdaX"), nb::arg("lambdaY"), nb::arg("lambdaT"),
             nb::arg("lambdaPx"), nb::arg("lambdaPy"), nb::arg("lambdaPt"),
             nb::arg("muxpx")=0.0, nb::arg("muypy")=0.0, nb::arg("mutpt")=0.0,
             nb::arg("meanX")=0.0, nb::arg("meanY")=0.0, nb::arg("meanT")=0.0,
             nb::arg("meanPx")=0.0, nb::arg("meanPy")=0.0, nb::arg("meanPt")=0.0,
             nb::arg("dispX")=0.0, nb::arg("dispPx")=0.0,
             nb::arg("dispY")=0.0, nb::arg("dispPy")=0.0,
             "A 6D Waterbag distribution"
        );

    nb::class_<distribution::SpinvMF>(md, "SpinvMF")
        .def(nb::init<
                 amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal
             >(),
             nb::arg("mux"), nb::arg("muy"), nb::arg("muz"),
             "A von Mises-Fisher (vMF) distribution on the unit 2-sphere, for particle spin."
        )
        .def_static("inverse_Langevin",
            &distribution::SpinvMF::inverse_Langevin,
            nb::arg("pmag"),
            "This function evaluates the inverse Langevin function, in order to return "
            "the value of concentration (kappa) required to produce a given polarization magnitude."
        )
    ;

    nb::class_<Envelope>(m, "Envelope")
        .def(nb::init<>())
        .def(nb::init<CovarianceMatrix, amrex::ParticleReal>())
        .def_prop_rw("envelope", &Envelope::covariance_matrix, &Envelope::set_covariance_matrix)
        .def_prop_rw("beam_intensity", &Envelope::beam_intensity, &Envelope::set_beam_intensity)
        .def("beam_moments",
            [](Envelope const & env, RefPart const & ref) {
                return diagnostics::reduced_beam_characteristics(env.covariance_matrix(), ref);
            },
            nb::arg("ref"),
            "Calculate beam moments (position and momentum moments, emittances,\n"
            "Twiss functions, dispersion, ...) from this envelope's covariance\n"
            "matrix and a reference particle. The envelope counterpart of\n"
            "ImpactXParticleContainer.beam_moments()."
        )
    ;

    m.def("create_envelope", &initialization::create_envelope);
}
