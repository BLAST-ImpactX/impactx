/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_REFERENCE_PARTICLE_H
#define IMPACTX_REFERENCE_PARTICLE_H

#include <ablastr/constant.H>

#include <AMReX_BLassert.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>
#include <AMReX_SmallMatrix.H>

#include <cmath>
#include <stdexcept>
#include <string>


namespace impactx
{
    /** This struct stores the reference particle attributes
     *  stored in ImpactXParticleContainer
     */
    struct RefPart
    {
        amrex::ParticleReal s = 0.0;  ///< integrated orbit path length, in meters
        amrex::ParticleReal x = 0.0;  ///< horizontal position x, in meters
        amrex::ParticleReal y = 0.0;  ///< vertical position y, in meters
        amrex::ParticleReal z = 0.0;  ///< longitudinal position z, in meters
        amrex::ParticleReal t = 0.0;  ///< clock time * c in meters
        amrex::ParticleReal px = 0.0; ///< momentum in x divided by m*c = beta_x*gamma [unitless]
        amrex::ParticleReal py = 0.0; ///< momentum in y divided by m*c = beta_y*gamma [unitless]
        amrex::ParticleReal pz = 0.0; ///< momentum in z divided by m*c = beta_z*gamma [unitless]
        amrex::ParticleReal pt = 0.0; ///< energy, normalized by rest energy
        amrex::ParticleReal mass = 0.0; ///< reference rest mass, in kg
        amrex::ParticleReal charge = 0.0; ///< reference charge, in C
        amrex::ParticleReal gyromagnetic_anomaly = 0.0; ///< anomalous magnetic moment [unitless]

        amrex::ParticleReal sedge = 0.0;  ///< value of s at entrance of the current beamline element

        /** Copy the reference particle
         *
         * Use this if you want to do an operation that modifies the reference particle,
         * but you want to avoid modifying the particle container that it is assigned to.
         */
        RefPart
        copy () const
        {
            return RefPart{*this};
        }

        /** Reset the reference particle
         *
         * @param keep_mass do not reset the reference particle mass
         * @param keep_charge do not reset the reference particle charge
         */
        void
        reset (bool keep_mass=false, bool keep_charge=false)
        {
            auto old_mass = mass;
            auto old_charge = charge;

            RefPart zero{};
            *this = zero;

            if (keep_mass) { mass = old_mass; }
            if (keep_charge) { charge = old_charge; }
        }

        /** Set the element edge to the current path length
         *
         * Call this when entering a beamline element: s-dependent (soft-edge) maps
         * integrate their on-axis field profile relative to this edge.
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void
        set_edge ()
        {
            sedge = s;
        }

        /** Set reference particle species by name
         *
         * Sets charge, mass, and gyromagnetic anomaly for a known particle species.
         *
         * @param species_name particle species name
         * @returns reference to this RefPart for chaining
         */
        RefPart &
        set_species (std::string const & species_name)
        {
            using namespace amrex::literals; // for _prt

            constexpr amrex::ParticleReal m_e = ablastr::constant::SI::m_e_v<amrex::ParticleReal>;
            constexpr amrex::ParticleReal m_p = ablastr::constant::SI::m_p_v<amrex::ParticleReal>;
            constexpr amrex::ParticleReal MeV_inv_c2 = ablastr::constant::SI::MeV_inv_c2_v<amrex::ParticleReal>;

            amrex::ParticleReal qe;
            amrex::ParticleReal massE;
            amrex::ParticleReal g_anomaly;

            // [known_species]
            if (species_name == "electron") {
                qe = -1.0;
                massE = m_e / MeV_inv_c2;
                g_anomaly = 0.00115965218062_prt;
            } else if (species_name == "positron") {
                qe = 1.0;
                massE = m_e / MeV_inv_c2;
                g_anomaly = 0.00115965218062_prt;
            } else if (species_name == "proton") {
                qe = 1.0;
                massE = m_p / MeV_inv_c2;
                g_anomaly = 1.7928473446_prt;
            } else if (species_name == "Hminus") {
                qe = -1.0;
                massE = (m_p + 2.0_prt * m_e) / MeV_inv_c2;  // neglect ~14 eV/c^2 binding energy
                // the closed-shell electrons leave the moment of the shielded proton:
                //   (1 + a) q / m = (1 + a_p) (1 - sigma) e / m_p
                // with sigma = 24.243189(9)e-6 from Kilich & Pachucki, PRA 112, 042813 (2025)
                g_anomaly = -3.7958216277_prt;
            }
            // [/known_species]
            else {
                throw std::runtime_error(
                    "Unknown species: '" + species_name +
                    "'. Known species: electron, positron, proton, Hminus. "
                    "For other species, set charge, mass, and gyromagnetic anomaly "
                    "individually via set_charge_qe(), set_mass_MeV(), and "
                    "set_gyromagnetic_anomaly()."
                );
            }

            set_charge_qe(qe);
            set_mass_MeV(massE);
            set_gyromagnetic_anomaly(g_anomaly);
            return *this;
        }

        /** Get reference particle relativistic gamma
         *
         * @returns relativistic gamma
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        amrex::ParticleReal
        gamma () const
        {
            amrex::ParticleReal const ref_gamma = -pt;
            return ref_gamma;
        }

        /** Get reference particle relativistic beta
         *
         * @returns relativistic beta
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        amrex::ParticleReal
        beta () const
        {
            using namespace amrex::literals;
            using amrex::Math::powi;

            amrex::ParticleReal const ref_gamma = -pt;
            amrex::ParticleReal const ref_beta = std::sqrt(1.0_prt - 1.0_prt / powi<2>(ref_gamma));
            return ref_beta;
        }

        /** Get reference particle beta*gamma
         *
         * @returns relativistic beta*gamma
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        amrex::ParticleReal
        beta_gamma () const
        {
            using namespace amrex::literals;
            using amrex::Math::powi;

            amrex::ParticleReal const ref_gamma = -pt;
            amrex::ParticleReal const ref_betagamma = std::sqrt(powi<2>(ref_gamma) - 1.0_prt);
            return ref_betagamma;
        }

        /** Get reference particle rest mass expressed in MeV
         *
         * @returns reference particle rest mass * c^2, expressed as an energy (MeV)
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        amrex::ParticleReal
        mass_MeV () const
        {
            using namespace amrex::literals;

            constexpr amrex::ParticleReal inv_MeV_invc2 = 1.0_prt / ablastr::constant::SI::MeV_inv_c2_v<amrex::ParticleReal>;
            return amrex::ParticleReal(mass * inv_MeV_invc2);
        }

        /** Set reference particle rest mass
         *
         * @param massE reference particle rest mass * c^2, expressed as an energy (MeV)
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        RefPart &
        set_mass_MeV (amrex::ParticleReal const massE)
        {
            using namespace amrex::literals;
            using amrex::Math::powi;

            AMREX_ASSERT_WITH_MESSAGE(massE != 0.0_prt,
                                      "set_mass_MeV: Mass cannot be zero!");

            mass = massE * ablastr::constant::SI::MeV_inv_c2_v<amrex::ParticleReal>;

            // re-scale pt and pz
            if (pt != 0.0_prt)
            {
                pt = -kin_energy_MeV() / massE - 1.0_prt;
                pz = std::sqrt(powi<2>(pt) - 1.0_prt);
            }

            return *this;
        }

        /** Get reference particle kinetic energy
         *
         * @returns kinetic energy in MeV
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        amrex::ParticleReal
        kin_energy_MeV () const
        {
            using namespace amrex::literals;

            amrex::ParticleReal const ref_gamma = -pt;
            amrex::ParticleReal const ref_kin_energy = mass_MeV() * (ref_gamma - 1.0_prt);
            return ref_kin_energy;
        }

        /** Set reference particle kinetic energy
         *
         * @param kin_energy initial kinetic energy (MeV)
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        RefPart &
        set_kin_energy_MeV (amrex::ParticleReal const kin_energy)
        {
            using namespace amrex::literals;
            using amrex::Math::powi;

            AMREX_ASSERT_WITH_MESSAGE(mass != 0.0_prt,
                                      "set_kin_energy_MeV: Set mass first!");

            px = 0.0;
            py = 0.0;
            pt = -kin_energy / mass_MeV() - 1.0_prt;
            pz = std::sqrt(powi<2>(pt) - 1.0_prt);

            return *this;
        }

        /** Get reference particle magnetic rigidity
         *
         * @returns magnetic rigidity Brho in T*m
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        amrex::ParticleReal
        rigidity_Tm () const
        {
            using namespace amrex::literals;
            using amrex::Math::powi;

            amrex::ParticleReal const ref_gamma = -pt;
            amrex::ParticleReal const ref_betagamma = std::sqrt(powi<2>(ref_gamma) - 1.0_prt);
            amrex::ParticleReal const ref_rigidity = mass*ref_betagamma*(ablastr::constant::SI::c)/charge;
            return ref_rigidity;
        }

        /** Get reference particle charge
         *
         * @returns charge in multiples of the (positive) elementary charge
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        amrex::ParticleReal
        charge_qe () const
        {
            using namespace amrex::literals;

            constexpr amrex::ParticleReal inv_qe = 1.0_prt / ablastr::constant::SI::q_e;
            return amrex::ParticleReal(charge * inv_qe);
        }

        /** Set reference particle charge
         *
         * @param charge_qe in multiples of the (positive) elementary charge
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        RefPart &
        set_charge_qe (amrex::ParticleReal const charge_qe)
        {
            using namespace amrex::literals;

            this->charge = charge_qe * ablastr::constant::SI::q_e;

            return *this;
        }

        /** Get reference particle charge to mass ratio
         *
         * @returns charge to mass ratio (in SI units of C/kg)
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        amrex::ParticleReal
        qm_ratio_SI () const
        {
            return charge / mass;
        }

        /** Set reference particle anomalous magnetic dipole moment
         *  (aka gyromagnetic anomaly).
         *
         * @param gyromagnetic_anomaly_ref unitless
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        RefPart &
        set_gyromagnetic_anomaly (amrex::ParticleReal const gyromagnetic_anomaly_ref)
        {
            using namespace amrex::literals;

            this->gyromagnetic_anomaly = gyromagnetic_anomaly_ref;

            return *this;
        }

        /** Get reference particle classical radius in meters
         *
         * @returns classical particle radius in m
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        amrex::ParticleReal
        radius_classical_m () const
        {
            using amrex::Math::powi;

            // always in double precision: products of these SI constants, e.g.
            // (charge / c)^2 / (4 pi epsilon_0) = 2.6e-45, underflow in single precision
            double const E_rest_SI = static_cast<double>(mass) *
                powi<2>(ablastr::constant::SI::c_v<double>);
            constexpr double inv_4pieps = 1.0 / (
                4.0 * ablastr::constant::math::pi_v<double> *
                ablastr::constant::SI::epsilon_0_v<double>);
            double const radius = inv_4pieps * powi<2>(static_cast<double>(charge)) / E_rest_SI;
            return static_cast<amrex::ParticleReal>(radius);
        }

    };

} // namespace impactx

#endif // IMPACTX_REFERENCE_PARTICLE_H
