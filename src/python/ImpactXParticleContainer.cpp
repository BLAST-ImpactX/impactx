/* Copyright 2022-2026 The ImpactX Community
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#include "pyImpactX.H"

#include <particles/ImpactXParticleContainer.H>
#include <diagnostics/ReducedBeamCharacteristics.H>

#include <ablastr/warn_manager/WarnManager.H>

#include <AMReX.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParticleContainer.H>

#include <algorithm>
#include <string>
#include <vector>

using namespace impactx;


void init_impactxparticlecontainer(nb::module_& m)
{
    nb::enum_<CoordSystem>(m, "CoordSystem")
        .value("s", CoordSystem::s)
        .value("t", CoordSystem::t)
        .export_values();

    nb::class_<
        ParIterSoA,
        amrex::ParIterSoA<RealSoA::nattribs, IntSoA::nattribs, amrex::PolymorphicArenaAllocator>
    > py_pariter_soa(m, "ImpactXParIter");
    py_pariter_soa
        .def(nb::init<ParIterSoA::ContainerType&, int>(),
             nb::arg("particle_container"), nb::arg("level"))
        .def(nb::init<ParIterSoA::ContainerType&, int, amrex::MFItInfo&>(),
             nb::arg("particle_container"), nb::arg("level"), nb::arg("info"))
    ;

    nb::class_<
        ParConstIterSoA,
        amrex::ParConstIterSoA<RealSoA::nattribs, IntSoA::nattribs, amrex::PolymorphicArenaAllocator>
    > py_parconstiter_soa(m, "ImpactXParConstIter");
    py_parconstiter_soa
        .def(nb::init<ParConstIterSoA::ContainerType&, int>(),
             nb::arg("particle_container"), nb::arg("level"))
        .def(nb::init<ParConstIterSoA::ContainerType&, int, amrex::MFItInfo&>(),
             nb::arg("particle_container"), nb::arg("level"), nb::arg("info"))
    ;

    nb::class_<
        ImpactXParticleContainer,
        amrex::ParticleContainerPureSoA<RealSoA::nattribs, IntSoA::nattribs, amrex::PolymorphicArenaAllocator>
    >(m, "ImpactXParticleContainer")
        //.def(nb::init<>())

        .def_prop_ro("coord_system",
            &ImpactXParticleContainer::GetCoordSystem,
            "Get the current coordinate system of particles in this container"
        )

        // simpler particle iterator loops: return types of this particle box
        // note: overwritten to return ImpactX instead of (py)AMReX iterators
        .def_prop_ro_static(
            "Iterator",
            [](nb::handle /* pc */){ return nb::type<impactx::ParIterSoA>(); },
            "ImpactX iterator for particle boxes"
        )
        .def_prop_ro_static(
            "ConstIterator",
            [](nb::handle /* pc */){ return nb::type<impactx::ParConstIterSoA>(); },
            "ImpactX constant iterator for particle boxes (read-only)"
        )

        .def("clear", &ImpactXParticleContainer::clear,
             nb::arg("keep_mass")=false, nb::arg("keep_charge")=false,
             "Empty the container and reset the reference particle"
        )
        // internal: there is a high-level Python wrapper that accepts more types
        .def("_add_n_particles",
             &ImpactXParticleContainer::AddNParticles,
             nb::arg("x"), nb::arg("y"), nb::arg("t"),
             nb::arg("px"), nb::arg("py"), nb::arg("pt"),
             nb::arg("qm"), nb::arg("bunch_charge")=nb::none(), nb::arg("w")=nb::none(),
             nb::arg("sx")=nb::none(), nb::arg("sy")=nb::none(), nb::arg("sz")=nb::none(),
             "Add new particles to the container for fixed s.\n\n"
             "Either the total charge (bunch_charge) or the weight of each\n"
             "particle (w) must be provided.\n"
             "With bunch_charge, each particle represents the same number of real\n"
             "particles with the charge of the reference particle, which must be\n"
             "set up before.\n\n"
             "Note: This can only be used *after* the initialization (grids) have\n"
             "      been created, meaning after the call to ImpactX.init_grids\n"
             "      has been made in the ImpactX class.\n\n"
             ":param x: positions in x\n"
             ":param y: positions in y\n"
             ":param t: positions as time-of-flight in c*t\n"
             ":param px: momentum in x\n"
             ":param py: momentum in y\n"
             ":param pt: momentum in t\n"
             ":param qm: charge over mass in 1/eV\n"
             ":param bunch_charge: magnitude of the total charge of the particles added in this "
             "call in C\n"
             ":param w: weight of each particle: how many real particles to represent\n"
             ":param sx: spin component in x\n"
             ":param sy: spin component in y\n"
             ":param sz: spin component in z\n"
        )
        // Getter-only property is intentional: it returns the live mutable
        // RefPart by reference.
        // A writable property (with assignment) would be ambiguous:
        // alias (Pythonic) or copy-in (safe) for the simulation-owned RefPart.
        .def_prop_ro("ref",
            [](ImpactXParticleContainer & pc) -> RefPart & {
                return pc.GetRefParticle();
            },
            "Access the reference particle."
        )
        .def("ref_particle",
            [](ImpactXParticleContainer & pc) -> RefPart & {
                impactx::python::warn(
                    "ref_particle() is deprecated. Use beam.ref instead.",
                    PyExc_DeprecationWarning,
                    2
                );
                return pc.GetRefParticle();
            },
            nb::rv_policy::reference_internal,
            "Access the reference particle.\n\n"
            "Deprecated: use ``beam.ref``."
        )
        .def("set_ref_particle",
             &ImpactXParticleContainer::SetRefParticle,
             nb::arg("refpart"),
             "Set reference particle attributes."
        )
        .def("set_bucket_length",
             &ImpactXParticleContainer::SetBucketLength,
             nb::arg("bucket_length"),
             "Set bucket length for particle boundary condition."
        )
        .def("min_and_max_positions",
             &ImpactXParticleContainer::MinAndMaxPositions,
             "Compute the min and max of the particle position in each dimension.\n\n"
             ":return: x_min, y_min, z_min, x_max, y_max, z_max"
        )
        .def("mean_and_std_positions",
             &ImpactXParticleContainer::MeanAndStdPositions,
             "Compute the mean and std of the particle position in each dimension.\n\n"
             ":return: x_mean, x_std, y_mean, y_std, z_mean, z_std"
        )
        .def("reduced_beam_characteristics",
             [](ImpactXParticleContainer & pc) {
                 impactx::python::warn(
                    "WARNING: reduced_beam_characteristics() is deprecated. "
                    "Use beam_moments() instead.",
                    PyExc_DeprecationWarning,
                    2
                 );
                 return diagnostics::reduced_beam_characteristics(pc);
             },
             "Compute reduced beam characteristics like the position and momentum moments of the particle distribution, as well as emittance and Twiss parameters."
        )
        .def("beam_moments",
             [](ImpactXParticleContainer & pc) {
                 return pc.beam_moments();
             },
             "Calculate beam moments at current ``s`` like the position and momentum moments of the particle "
             "distribution, as well as emittance and Twiss parameters."
        )
        .def("beam_moments_history_list",
             [](ImpactXParticleContainer & pc) {
                 return pc.beam_moments_history();
             },
             "Return the history of the beam moments on every step."
        )
        .def("record_beam_moments",
             [](ImpactXParticleContainer & pc) {
                 return pc.record_beam_moments();
             },
             "Calculate & record the beam moments at current s"
        )
        .def("reset_beam_moments_history",
             [](ImpactXParticleContainer & pc) {
                 return pc.reset_beam_moments_history();
             },
             "Reset the history of the beam moments."
        )
        .def_prop_rw("store_beam_moments",
            [](ImpactXParticleContainer & pc){ return pc.store_beam_moments; },
            [](ImpactXParticleContainer & pc, bool record){ pc.store_beam_moments = record; },
            "In situ calculate and store the beam moments for every simulation step."
        )

        // TODO: cleverly pass the list of rho multifabs as references
        /*
        .def("deposit_charge",
             &ImpactXParticleContainer::DepositCharge,
             nb::arg("rho"), nb::arg("ref_ratio"),
             "Charge deposition"
        )
        */
    ;

    py_pariter_soa.def("pc", &ParIterSoA::pc);
    py_parconstiter_soa.def("pc", &ParConstIterSoA::pc);
}
