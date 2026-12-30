/* Copyright 2022-2026 The ImpactX Community
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#include "pyImpactX.H"

#include <particles/ReferenceParticle.H>
#include <AMReX.H>

using namespace impactx;


void init_refparticle(nb::module_& m)
{
    nb::class_<RefPart>(m, "RefPart")
        .def(nb::init<>(),
             "This struct stores the reference particle attributes\n"
             "stored in ImpactXParticleContainer."
        )
        .def_rw("s", &RefPart::s, "integrated orbit path length [m]")
        .def_rw("x", &RefPart::x, "horizontal position x [m]")
        .def_rw("y", &RefPart::y, "vertical position y [m]")
        .def_rw("z", &RefPart::z, "longitudinal position y [m]")
        .def_rw("t", &RefPart::t, "clock time * c [m]")
        .def_rw("px", &RefPart::px, "momentum in x divided by m*c = beta_x*gamma [unitless]")
        .def_rw("py", &RefPart::py, "momentum in y divided by m*c = beta_y*gamma [unitless]")
        .def_rw("pz", &RefPart::pz, "momentum in z divided by m*c = beta_z*gamma [unitless]")
        .def_rw("pt", &RefPart::pt, "energy deviation, normalized by rest energy")
        .def_rw("mass", &RefPart::mass, "reference rest mass [kg]")
        .def_rw("charge", &RefPart::charge, "reference charge [C]")
        .def_rw("gyromagnetic_anomaly", &RefPart::gyromagnetic_anomaly, "reference particle gyromagnetic anomaly [unitless]")

        .def_rw("sedge", &RefPart::sedge, "value of s at entrance of the current beamline element")

        .def_prop_ro("charge_qe", &RefPart::charge_qe, "Get reference particle charge (positive elementary charge)")
        .def_prop_ro("gamma", &RefPart::gamma, "Get reference particle relativistic gamma")
        .def_prop_ro("beta", &RefPart::beta, "Get reference particle relativistic beta")
        .def_prop_ro("beta_gamma", &RefPart::beta_gamma, "Get reference particle beta*gamma")
        .def_prop_ro("mass_MeV", &RefPart::mass_MeV, "Get reference particle rest mass * c^2, expressed as an energy [MeV]")
        .def_prop_ro("kin_energy_MeV", &RefPart::kin_energy_MeV, "Get reference particle energy [MeV]")
        .def_prop_ro("rigidity_Tm", &RefPart::rigidity_Tm, "Get reference particle magnetic rigidity Brho [T*m]")
        .def_prop_ro("qm_ratio_SI", &RefPart::qm_ratio_SI, "Get reference particle charge to mass ratio [C/kg]")
        .def_prop_ro("radius_classical_m", &RefPart::radius_classical_m, "Get reference particle classical radius [m]")

        .def("copy", &RefPart::copy,
             nb::rv_policy::copy,
             "Copy the reference particle")
        .def("reset", &RefPart::reset,
             nb::arg("keep_mass")=false, nb::arg("keep_charge")=false,
             "Reset the reference particle")
        .def("set_charge_qe", &RefPart::set_charge_qe,
             nb::rv_policy::reference_internal,
             "Set reference particle charge (positive elementary charge) [q_e]", nb::arg("charge_qe"))
        .def("set_mass_MeV", &RefPart::set_mass_MeV,
             nb::rv_policy::reference_internal,
             "Set reference particle rest mass * c^2, expressed as an energy [MeV]", nb::arg("mass_MeV"))
        .def("set_kin_energy_MeV", &RefPart::set_kin_energy_MeV,
             nb::rv_policy::reference_internal,
             "Set reference particle kinetic energy [MeV]", nb::arg("kin_energy_MeV"))
        .def("set_gyromagnetic_anomaly", &RefPart::set_gyromagnetic_anomaly,
             nb::rv_policy::reference_internal,
             "Set reference particle gyromagnetic anomaly value (for spin tracking)", nb::arg("gyromagnetic_anomaly"))
        .def("set_species", &RefPart::set_species,
             nb::rv_policy::reference_internal,
             "Set reference particle species by name.\n\n"
             "Sets charge, mass, and gyromagnetic anomaly for a known particle species.\n"
             "Returns self for chaining, e.g.: ref.set_species(\"electron\").set_kin_energy_MeV(2.0e3)",
             nb::arg("species_name"))
    ;
}
