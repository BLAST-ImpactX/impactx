/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Chad Mitchell, Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_INTEGRATORS_H_
#define IMPACTX_INTEGRATORS_H_

#include "particles/ReferenceParticle.H"

#include <AMReX_Algorithm.H>     // for max
#include <AMReX_Array.H>         // for GpuArray
#include <AMReX_Extension.H>     // for AMREX_RESTRICT
#include <AMReX_REAL.H>          // for ParticleReal
#include <AMReX_SmallMatrix.H>   // for SmallVector

#include <cmath>
#include <limits>


namespace impactx::integrators
{

   /** A second-order symplectic integrator based on a Hamiltonian
    *  splitting H = H_1 + H_2.  This is a generalization of the second-
    *  order leapfrog algorithm.  For a detailed overview:
    *
    *  E. Hairer et al, Geometric Numerical Integration:  Structure-
    *  Preserving Algorithms for Ordinary Differential Equations,
    *  2nd ed, Springer, Berlin, 2006.
    *
    * @param refpart  Reference particle data
    * @param zin  Initial value of independent variable (z-location)
    * @param zout  Final value of independent variable (z-location)
    * @param nsteps  Number of integration steps
    * @param element  Element defining the two maps associated with H_1 and H_2
    */
    template <typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp2_integrate (
        RefPart & refpart,
        amrex::ParticleReal const zin,
        amrex::ParticleReal const zout,
        int const nsteps,
        T_Element const & element
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        // initialize numerical integration parameters
        amrex::ParticleReal const dz = (zout - zin) / static_cast<amrex::ParticleReal>(nsteps);
        amrex::ParticleReal const tau1 = dz * 0.5_prt;
        amrex::ParticleReal const tau2 = dz;

        // initialize the value of the independent variable
        amrex::ParticleReal zeval = zin;

        // loop over integration steps
        for(int j=0; j < nsteps; ++j)
        {
            element.map1(tau1,refpart,zeval);
            element.map2(tau2,refpart,zeval);
            element.map1(tau1,refpart,zeval);
        }
    }

   /** A second-order symplectic integrator based on a Hamiltonian
    *  splitting H = H_1 + H_2 + H_3.  This is the result of applying
    *  the two-terms splitting of symp2_integrate twice in succession.
    *  The form shown here appears, for example, in:
    *
    *  R. D. Ryne, Computational Methods in Accelerator Physics,
    *  USPAS lecture notes, 2009.
    *
    * @param refpart  Reference particle data
    * @param zin  Initial value of independent variable (z-location)
    * @param zout  Final value of independent variable (z-location)
    * @param nsteps  Number of integration steps
    * @param element  Element defining the two maps associated with H_1 and H_2
    */
    template <typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp2_integrate_split3 (
        RefPart & refpart,
        amrex::ParticleReal const zin,
        amrex::ParticleReal const zout,
        int const nsteps,
        T_Element const & element
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        // initialize numerical integration parameters
        amrex::ParticleReal const dz = (zout - zin) / static_cast<amrex::ParticleReal>(nsteps);
        amrex::ParticleReal const tau1 = dz * 0.5_prt;
        amrex::ParticleReal const tau2 = dz * 0.5_prt;
        amrex::ParticleReal const tau3 = dz;

        // initialize the value of the independent variable
        amrex::ParticleReal zeval = zin;

        // loop over integration steps
        for(int j=0; j < nsteps; ++j)
        {
            element.map1(tau1,refpart,zeval);
            element.map2(tau2,refpart,zeval);
            element.map3(tau3,refpart,zeval);
            element.map2(tau2,refpart,zeval);
            element.map1(tau1,refpart,zeval);
        }
    }

   /** A fourth-order symplectic integrator based on a Hamiltonian
    *  splitting H = H_1 + H_2.  This is the result of applying
    *  the two-terms splitting of symp2_integrate together with
    *  the method of Yoshida.
    *
    *  H. Yoshida, Phys. Lett. A 150, 292-268 (1990).
    *
    *  The form shown here appears, for example, in:
    *
    *  E. Forest and R. D. Ruth, Physica D 43, 105-117 (1990).
    *
    * @param refpart  Reference particle data
    * @param zin  Initial value of independent variable (z-location)
    * @param zout  Final value of independent variable (z-location)
    * @param nsteps  Number of integration steps
    * @param element  Element defining the two maps associated with H_1 and H_2
    */
    template <typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp4_integrate (
        RefPart & refpart,
        amrex::ParticleReal const zin,
        amrex::ParticleReal const zout,
        int const nsteps,
        T_Element const & element
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        // initialize numerical integration parameters
        amrex::ParticleReal const dz = (zout - zin) / static_cast<amrex::ParticleReal>(nsteps);
        constexpr amrex::ParticleReal alpha = -0.2599210498948732_prt;  // C++26: 1_prt - std::pow(2_prt,1_prt/3_prt);
        amrex::ParticleReal const tau2 = dz / (1_prt + alpha);
        amrex::ParticleReal const tau1 = tau2*0.5_prt;
        amrex::ParticleReal const tau3 = alpha*tau1;
        amrex::ParticleReal const tau4 = (alpha - 1_prt)*tau2;

        // initialize the value of the independent variable
        amrex::ParticleReal zeval = zin;

        // loop over integration steps
        for (int j=0; j < nsteps; ++j)
        {
            element.map1(tau1,refpart,zeval);
            element.map2(tau2,refpart,zeval);
            element.map1(tau3,refpart,zeval);
            element.map2(tau4,refpart,zeval);
            element.map1(tau3,refpart,zeval);
            element.map2(tau2,refpart,zeval);
            element.map1(tau1,refpart,zeval);
        }
    }

   /** A second-order symplectic integrator based on a Hamiltonian
    *  splitting H = H_1 + H_2.  This is a generalization of the second-
    *  order leapfrog algorithm.  For a detailed overview:
    *
    *  E. Hairer et al, Geometric Numerical Integration:  Structure-
    *  Preserving Algorithms for Ordinary Differential Equations,
    *  2nd ed, Springer, Berlin, 2006.
    *
    * @param particle  Particle phase space data in a 6-vector
    * @param zin  Initial value of independent variable (z-location)
    * @param zout  Final value of independent variable (z-location)
    * @param nsteps  Number of integration steps
    * @param refpart  Reference particle data
    * @param element  Element defining the two maps associated with H_1 and H_2
    */
    template <typename T_Real, typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp2_integrate_particle (
        amrex::SmallVector<T_Real, 6, 1> & particle,
        amrex::ParticleReal const zin,
        amrex::ParticleReal const zout,
        int const nsteps,
        RefPart const & refpart,
        T_Element const & element
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        // initialize numerical integration parameters
        amrex::ParticleReal const dz = (zout - zin) / static_cast<amrex::ParticleReal>(nsteps);
        amrex::ParticleReal const tau1 = dz * 0.5_prt;
        amrex::ParticleReal const tau2 = dz;

        // initialize the value of the independent variable
        amrex::ParticleReal zeval = zin;

        // loop over integration steps
        for(int j=0; j < nsteps; ++j)
        {
            element.map1(tau1,particle,zeval,refpart);
            element.map2(tau2,particle,zeval,refpart);
            element.map1(tau1,particle,zeval,refpart);
        }
    }

   /** A second-order symplectic integrator based on a Hamiltonian
    *  splitting H = H_1 + H_2 + H_3.  This is the result of applying
    *  the two-terms splitting of symp2_integrate twice in succession.
    *  The form shown here appears, for example, in:
    *
    *  R. D. Ryne, Computational Methods in Accelerator Physics,
    *  USPAS lecture notes, 2009.
    *
    * @param particle  Particle phase space data in a 6-vector
    * @param state  Element-defined data passed to every map, e.g., to reuse values
    *               from one map in the next
    * @param zin  Initial value of independent variable (z-location)
    * @param zout  Final value of independent variable (z-location)
    * @param nsteps  Number of integration steps
    * @param refpart  Reference particle data
    * @param element  Element defining the maps associated with H_1, H_2, H_3
    */
    template <typename T_Real, typename T_State, typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp2_integrate_split3_particle (
        amrex::SmallVector<T_Real, 6, 1> & particle,
        T_State & state,
        amrex::ParticleReal const zin,
        amrex::ParticleReal const zout,
        int const nsteps,
        RefPart const & refpart,
        T_Element const & element
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        // initialize numerical integration parameters
        amrex::ParticleReal const dz = (zout - zin) / static_cast<amrex::ParticleReal>(nsteps);
        amrex::ParticleReal const tau1 = dz * 0.5_prt;
        amrex::ParticleReal const tau2 = dz * 0.5_prt;
        amrex::ParticleReal const tau3 = dz;

        // initialize the value of the independent variable
        amrex::ParticleReal zeval = zin;

        // loop over integration steps
        for(int j=0; j < nsteps; ++j)
        {
            element.map1(tau1,particle,state,zeval,refpart);
            element.map2(tau2,particle,state,zeval,refpart);
            element.map3(tau3,particle,state,zeval,refpart);
            element.map2(tau2,particle,state,zeval,refpart);
            element.map1(tau1,particle,state,zeval,refpart);
        }
    }



   /** A fourth-order symplectic integrator based on a Hamiltonian
    *  splitting H = H_1 + H_2.  This is the result of applying
    *  the two-terms splitting of symp2_integrate together with
    *  the method of Yoshida.
    *
    *  H. Yoshida, Phys. Lett. A 150, 292-268 (1990).
    *
    *  The form shown here appears, for example, in:
    *
    *  E. Forest and R. D. Ruth, Physica D 43, 105-117 (1990).
    *
    * @param particle  Particle phase space data in a 6-vector
    * @param zin  Initial value of independent variable (z-location)
    * @param zout  Final value of independent variable (z-location)
    * @param nsteps  Number of integration steps
    * @param refpart  Reference particle data
    * @param element  Element defining the two maps associated with H_1 and H_2
    */
    template <typename T_Real, typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp4_integrate_particle (
        amrex::SmallVector<T_Real, 6, 1> & particle,
        amrex::ParticleReal const zin,
        amrex::ParticleReal const zout,
        int const nsteps,
        RefPart const & refpart,
        T_Element const & element
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        // initialize numerical integration parameters
        amrex::ParticleReal const dz = (zout - zin) / static_cast<amrex::ParticleReal>(nsteps);
        constexpr amrex::ParticleReal alpha = -0.2599210498948732_prt;  // C++26: 1_prt - std::pow(2_prt,1_prt/3_prt);
        amrex::ParticleReal const tau2 = dz/(1_prt + alpha);
        amrex::ParticleReal const tau1 = tau2*0.5_prt;
        amrex::ParticleReal const tau3 = alpha*tau1;
        amrex::ParticleReal const tau4 = (alpha - 1_prt)*tau2;

        // initialize the value of the independent variable
        amrex::ParticleReal zeval = zin;

        // loop over integration steps
        for (int j=0; j < nsteps; ++j)
        {
            element.map1(tau1,particle,zeval,refpart);
            element.map2(tau2,particle,zeval,refpart);
            element.map1(tau3,particle,zeval,refpart);
            element.map2(tau4,particle,zeval,refpart);
            element.map1(tau3,particle,zeval,refpart);
            element.map2(tau2,particle,zeval,refpart);
            element.map1(tau1,particle,zeval,refpart);
        }
    }


   /** A sixth-order symplectic integrator based on a Hamiltonian
    *  splitting H = H_1 + H_2.  The implementation below
    *  requires a reduced number of map evaluations (15 total)
    *  compared to direct use of the Yoshida construction, which
    *  requires three compositions of a fourth-order integrator step,
    *  each involving seven map evaluations (when expressed
    *  in the form obtained by Forest and Ruth, above).
    *  It is based on Section 5 of:
    *
    *  H. Yoshida, Phys. Lett. A 150, 292-268 (1990),
    *
    *  and appears also in Section V.3.2 (3.11) of:
    *
    *  E. Hairer et al, Geometric Numerical Integration, 2nd ed.,
    *  Springer-Verlag, Berlin, 2006.
    *
    * @param particle  Particle phase space data in a 6-vector
    * @param zin  Initial value of independent variable (z-location)
    * @param zout  Final value of independent variable (z-location)
    * @param nsteps  Number of integration steps
    * @param refpart  Reference particle data
    * @param element  Element defining the two maps associated with H_1 and H_2
    */
    template <typename T_Real, typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp6_integrate_particle (
        amrex::SmallVector<T_Real, 6, 1> & particle,
        amrex::ParticleReal const zin,
        amrex::ParticleReal const zout,
        int const nsteps,
        RefPart const & refpart,
        T_Element const & element
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        // initialize numerical integration parameters
        amrex::ParticleReal const dz = (zout - zin) / static_cast<amrex::ParticleReal>(nsteps);
        amrex::ParticleReal const w0 = 1.31518632068391121888424973_prt;
        amrex::ParticleReal const w1 = -1.17767998417887100694641568_prt;
        amrex::ParticleReal const w2 = 0.23557321335935813368479318_prt;
        amrex::ParticleReal const w3 = 0.78451361047755726381949763_prt;

        amrex::ParticleReal const tau1 = w3 * dz / 2_prt;
        amrex::ParticleReal const tau2 = w3 * dz;
        amrex::ParticleReal const tau3 = (w3 + w2) * dz / 2_prt;
        amrex::ParticleReal const tau4 = w2 * dz;
        amrex::ParticleReal const tau5 = (w2 + w1) * dz / 2_prt;
        amrex::ParticleReal const tau6 = w1 * dz;
        amrex::ParticleReal const tau7 = (w1 + w0) * dz / 2_prt;
        amrex::ParticleReal const tau8 = w0 * dz;

        // initialize the value of the independent variable
        amrex::ParticleReal zeval = zin;

        // loop over integration steps
        for (int j=0; j < nsteps; ++j)
        {
            element.map1(tau1,particle,zeval,refpart);
            element.map2(tau2,particle,zeval,refpart);
            element.map1(tau3,particle,zeval,refpart);
            element.map2(tau4,particle,zeval,refpart);
            element.map1(tau5,particle,zeval,refpart);
            element.map2(tau6,particle,zeval,refpart);
            element.map1(tau7,particle,zeval,refpart);
            element.map2(tau8,particle,zeval,refpart);
            element.map1(tau7,particle,zeval,refpart);
            element.map2(tau6,particle,zeval,refpart);
            element.map1(tau5,particle,zeval,refpart);
            element.map2(tau4,particle,zeval,refpart);
            element.map1(tau3,particle,zeval,refpart);
            element.map2(tau2,particle,zeval,refpart);
            element.map1(tau1,particle,zeval,refpart);
        }
    }

   /** A second-order symplectic integration step based on a Hamiltonian
    *  splitting H = H_1 + H_2, with spin included.  The effect of spin
    *  is included by adding a third term in the splitting of the vector field,
    *  corresponding to the update from the Thomas-BMT equation.  This results
    *  in a net 3-term splitting, where map3 applies the spin map.
    *
    *  The algorithm is correct to second-order in the stepsize, with respect
    *  to both orbit and spin data.
    *
    * @param particle  Particle phase space data in a 6-vector
    * @param particle_spin  Particle spin data in a 3-vector
    * @param tau  Size of the step in s
    * @param zeval  Evaluation point in s
    * @param refpart  Reference particle data
    * @param element  Element defining the maps associated with H_1, H_2, and spin.
    */
    template <typename T_Real, typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp2_integrate_particle_spin_step (
        amrex::SmallVector<T_Real, 6, 1> & particle,
        amrex::SmallVector<T_Real, 3, 1> & particle_spin,
        amrex::ParticleReal const tau,
        amrex::ParticleReal & zeval,
        RefPart const & refpart,
        T_Element const & element
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        // initialize numerical integration parameters
        amrex::ParticleReal const tau1 = tau*0.5_prt;
        amrex::ParticleReal const tau2 = tau*0.5_prt;
        amrex::ParticleReal const tau3 = tau;

        // a single second-order step
        element.map1(tau1,particle,zeval,refpart);
        element.map2(tau2,particle,zeval,refpart);
        element.map3(tau3,particle,particle_spin,zeval,refpart);
        element.map2(tau2,particle,zeval,refpart);
        element.map1(tau1,particle,zeval,refpart);
    }

   /** A fourth-order symplectic integration step based on a Hamiltonian
    *  splitting H = H_1 + H_2, with spin included.  The effect of spin
    *  is included by adding a third term in the splitting of the vector field,
    *  corresponding to the update from the Thomas-BMT equation.  This results
    *  in a net 3-term splitting, where map3 applies the spin map.
    *
    *  The algorithm is correct to fourth-order in the stepsize, with respect
    *  to both orbit and spin data.  Currently, this is obtained by using the
    *  Yoshida method.
    *
    * @param particle  Particle phase space data in a 6-vector
    * @param particle_spin  Particle spin data in a 3-vector
    * @param tau  Size of the step in s
    * @param zeval  Evaluation point in s
    * @param refpart  Reference particle data
    * @param element  Element defining the maps associated with H_1, H_2, and spin.
    */
    template <typename T_Real, typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp4_integrate_particle_spin_step (
        amrex::SmallVector<T_Real, 6, 1> & particle,
        amrex::SmallVector<T_Real, 3, 1> & particle_spin,
        amrex::ParticleReal const tau,
        amrex::ParticleReal & zeval,
        RefPart const & refpart,
        T_Element const & element
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        // initialize numerical integration parameters (Yoshida)
        constexpr amrex::ParticleReal a = 1.2599210498948732_prt;  // C++26 std::pow(2_prt,1_prt/3_prt);
        constexpr amrex::ParticleReal z0 = 1_prt / (2_prt - a);
        constexpr amrex::ParticleReal z1 = -a / (2_prt - a);
        amrex::ParticleReal const tau1 = tau*z0;
        amrex::ParticleReal const tau2 = tau*z1;

        // a single fourth-order step
        symp2_integrate_particle_spin_step(particle,particle_spin,tau1,zeval,refpart,element);
        symp2_integrate_particle_spin_step(particle,particle_spin,tau2,zeval,refpart,element);
        symp2_integrate_particle_spin_step(particle,particle_spin,tau1,zeval,refpart,element);
    }


   /** A sixth-order symplectic integration step based on a Hamiltonian
    *  splitting H = H_1 + H_2, with spin included.  The effect of spin
    *  is included by adding a third term in the splitting of the vector field,
    *  corresponding to the update from the Thomas-BMT equation.  This results
    *  in a net 3-term splitting, where map3 applies the spin map.
    *
    *  The algorithm is correct to sixth-order in the stepsize, with respect
    *  to both orbit and spin data.  Currently, this is obtained by using the
    *  Yoshida method.
    *
    * @param particle  Particle phase space data in a 6-vector
    * @param particle_spin  Particle spin data in a 3-vector
    * @param tau  Size of the step in s
    * @param zeval  Evaluation point in s
    * @param refpart  Reference particle data
    * @param element  Element defining the maps associated with H_1, H_2, and spin.
    */
    template <typename T_Real, typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp6_integrate_particle_spin_step (
        amrex::SmallVector<T_Real, 6, 1> & particle,
        amrex::SmallVector<T_Real, 3, 1> & particle_spin,
        amrex::ParticleReal const tau,
        amrex::ParticleReal & zeval,
        RefPart const & refpart,
        T_Element const & element
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        // initialize numerical integration parameters (Yoshida)
        constexpr amrex::ParticleReal a = 1.148698354997035_prt;  // C++26 std::pow(2_prt,1_prt/5_prt);
        constexpr amrex::ParticleReal z0 = 1_prt / (2_prt - a);
        constexpr amrex::ParticleReal z1 = -a / (2_prt - a);
        amrex::ParticleReal const tau1 = tau * z0;
        amrex::ParticleReal const tau2 = tau * z1;

        // a single sixth-order step
        symp4_integrate_particle_spin_step(particle,particle_spin,tau1,zeval,refpart,element);
        symp4_integrate_particle_spin_step(particle,particle_spin,tau2,zeval,refpart,element);
        symp4_integrate_particle_spin_step(particle,particle_spin,tau1,zeval,refpart,element);
    }


   /** A symplectic integrator based on a Hamiltonian
    *  splitting H = H_1 + H_2, with spin included.  The effect of spin
    *  is included by adding a third term in the splitting of the vector field,
    *  corresponding to the update from the Thomas-BMT equation.  This results
    *  in a net 3-term splitting, where map3 applies the spin map.
    *
    *  The algorithm is correct to second-order in the stepsize, with respect
    *  to both orbit and spin data.
    *
    * @param particle  Particle phase space data in a 6-vector
    * @param particle_spin  Particle spin data in a 3-vector
    * @param zin  Initial value of independent variable (z-location)
    * @param zout  Final value of independent variable (z-location)
    * @param nsteps  Number of integration steps
    * @param int_order Order of numerical integration (2, 4, or 6)
    * @param refpart  Reference particle data
    * @param element  Element defining the maps associated with H_1, H_2, and spin.
    */
    template <typename T_Real, typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp_integrate_particle_spin (
        amrex::SmallVector<T_Real, 6, 1> & particle,
        amrex::SmallVector<T_Real, 3, 1> & particle_spin,
        amrex::ParticleReal const zin,
        amrex::ParticleReal const zout,
        int const nsteps,
        int int_order,
        RefPart const & refpart,
        T_Element const & element
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        // initialize numerical integration parameters
        amrex::ParticleReal const dz = (zout - zin) / static_cast<amrex::ParticleReal>(nsteps);

        // initialize the value of the independent variable
        amrex::ParticleReal zeval = zin;

        // loop over integration steps
        for(int j=0; j < nsteps; ++j)
        {
            if (int_order == 2) {
                symp2_integrate_particle_spin_step(particle,particle_spin,dz,zeval,refpart,element);
            } else if (int_order == 4) {
                symp4_integrate_particle_spin_step(particle,particle_spin,dz,zeval,refpart,element);
            } else if (int_order == 6) {
                symp6_integrate_particle_spin_step(particle,particle_spin,dz,zeval,refpart,element);
            } else {
                symp2_integrate_particle_spin_step(particle,particle_spin,dz,zeval,refpart,element);
            }
        }
    }


   /** Phase space of a particle in the middle of the stages of one step of
    *  semiexplicit_integrator_step, for the push of its spin.
    *
    * A step is a symmetric composition of stages (one, three or seven for
    * int_order 2, 4 or 6), each of which is symmetric and of second order.
    * This remains true if the spin precesses in the middle of every stage, in the
    * field at the position that the particle has there: the push of the spin thus
    * has the order of the push of the orbit.
    */
    struct SemiexplicitStages
    {
        static constexpr int max_num = 7;

        int num = 0; //!< number of stages

        //! phase space 6-vector in the middle of the stage
        amrex::GpuArray<amrex::SmallVector<amrex::ParticleReal, 6, 1>, max_num> particle;
        //! location in the middle of the stage
        amrex::GpuArray<amrex::ParticleReal, max_num> zeval;
        //! size of the stage
        amrex::GpuArray<amrex::ParticleReal, max_num> tau;
    };


   /** Applying the middle map of a stage on the extended phase space, for use
    *  within extended_phase_space_map.
    *
    * @param tau Size of the stage
    * @param particle1 Particle phase space data in a 6-vector
    * @param particle2 Particle phase space data in a 6-vector
    * @param element Element defining the two maps associated with H_1 and H_2
    * @param zeval1 Evaluation point in s for particle1
    * @param zeval2 Evaluation point in s for particle2, in the middle of the stage
    * @param[in,out] stages if not null, record the middle of the stage
    */
    template <typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void extended_phase_space_middle_map(
        amrex::ParticleReal const tau,
        amrex::SmallVector<amrex::ParticleReal, 6, 1> & particle1,
        amrex::SmallVector<amrex::ParticleReal, 6, 1> & particle2,
        T_Element const & element,
        amrex::ParticleReal & zeval1,
        amrex::ParticleReal & zeval2,
        SemiexplicitStages * stages
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        if (stages == nullptr) {
           element.map(tau,particle2,particle1,zeval2,zeval1);
           return;
        }

        // the map is linear in tau: halfway through it, the phase space is the mean of
        // the one before and after it.  The particle is the mean of both copies.
        int const i = stages->num;
        stages->num += 1;
        stages->tau[i] = tau;
        stages->zeval[i] = zeval2;
        stages->particle[i] = particle1 + particle2;
        element.map(tau,particle2,particle1,zeval2,zeval1);
        stages->particle[i] = (stages->particle[i] + particle1 + particle2) * 0.25_prt;
    }


   /** Applying a map on the extended phase space, for use within
    *  semiexplicit_integrator_step.
    *
    *
    * @param tau Step size
    * @param particle1 Particle phase space data in a 6-vector
    * @param particle2 Particle phase space data in a 6-vector
    * @param element Element defining the two maps associated with H_1 and H_2
    * @param zeval Evaluation point in s
    * @param int_order Order used for symplectic integration (2, 4 or 6)
    * @param[out] stages if not null, record the middle of the stages
    */
    template <typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void extended_phase_space_map(
        amrex::ParticleReal const tau,
        amrex::SmallVector<amrex::ParticleReal, 6, 1> & particle1,
        amrex::SmallVector<amrex::ParticleReal, 6, 1> & particle2,
        T_Element const & element,
        amrex::ParticleReal const zeval,
        int const int_order,
        SemiexplicitStages * stages = nullptr
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        if (stages != nullptr) { stages->num = 0; }

        if (int_order==2) {

           // initialize numerical integration parameters
           amrex::ParticleReal const tau1 = tau/2.0_prt;
           amrex::ParticleReal const tau2 = tau;
           amrex::ParticleReal zeval1 = zeval;
           amrex::ParticleReal zeval2 = zeval;

           // Apply the map on the extended phase space
           element.map(tau1,particle1,particle2,zeval1,zeval2);
           extended_phase_space_middle_map(tau2,particle1,particle2,element,zeval1,zeval2,stages);
           element.map(tau1,particle1,particle2,zeval1,zeval2);

        } else if (int_order==4) {

           // initialize numerical integration parameters
           amrex::ParticleReal const alpha = 1_prt - std::pow(2_prt,1_prt/3_prt);
           amrex::ParticleReal const tau2 = tau/(1_prt + alpha);
           amrex::ParticleReal const tau1 = tau2*0.5_prt;
           amrex::ParticleReal const tau3 = alpha*tau1;
           amrex::ParticleReal const tau4 = (alpha - 1_prt)*tau2;
           amrex::ParticleReal zeval1 = zeval;
           amrex::ParticleReal zeval2 = zeval;

           // Apply the map on the extended phase space
           element.map(tau1,particle1,particle2,zeval1,zeval2);
           extended_phase_space_middle_map(tau2,particle1,particle2,element,zeval1,zeval2,stages);
           element.map(tau3,particle1,particle2,zeval1,zeval2);
           extended_phase_space_middle_map(tau4,particle1,particle2,element,zeval1,zeval2,stages);
           element.map(tau3,particle1,particle2,zeval1,zeval2);
           extended_phase_space_middle_map(tau2,particle1,particle2,element,zeval1,zeval2,stages);
           element.map(tau1,particle1,particle2,zeval1,zeval2);

        } else if (int_order==6) {

           // initialize numerical integration parameters (int_order = 6)
           amrex::ParticleReal const w0 = 1.31518632068391121888424973_prt;
           amrex::ParticleReal const w1 = -1.17767998417887100694641568_prt;
           amrex::ParticleReal const w2 = 0.23557321335935813368479318_prt;
           amrex::ParticleReal const w3 = 0.78451361047755726381949763_prt;

           amrex::ParticleReal const tau1 = w3 * tau / 2_prt;
           amrex::ParticleReal const tau2 = w3 * tau;
           amrex::ParticleReal const tau3 = (w3 + w2) * tau / 2_prt;
           amrex::ParticleReal const tau4 = w2 * tau;
           amrex::ParticleReal const tau5 = (w2 + w1) * tau / 2_prt;
           amrex::ParticleReal const tau6 = w1 * tau;
           amrex::ParticleReal const tau7 = (w1 + w0) * tau / 2_prt;
           amrex::ParticleReal const tau8 = w0 * tau;
           amrex::ParticleReal zeval1 = zeval;
           amrex::ParticleReal zeval2 = zeval;

           // Apply the map on the extended phase space
           element.map(tau1,particle1,particle2,zeval1,zeval2);
           extended_phase_space_middle_map(tau2,particle1,particle2,element,zeval1,zeval2,stages);
           element.map(tau3,particle1,particle2,zeval1,zeval2);
           extended_phase_space_middle_map(tau4,particle1,particle2,element,zeval1,zeval2,stages);
           element.map(tau5,particle1,particle2,zeval1,zeval2);
           extended_phase_space_middle_map(tau6,particle1,particle2,element,zeval1,zeval2,stages);
           element.map(tau7,particle1,particle2,zeval1,zeval2);
           extended_phase_space_middle_map(tau8,particle1,particle2,element,zeval1,zeval2,stages);
           element.map(tau7,particle1,particle2,zeval1,zeval2);
           extended_phase_space_middle_map(tau6,particle1,particle2,element,zeval1,zeval2,stages);
           element.map(tau5,particle1,particle2,zeval1,zeval2);
           extended_phase_space_middle_map(tau4,particle1,particle2,element,zeval1,zeval2,stages);
           element.map(tau3,particle1,particle2,zeval1,zeval2);
           extended_phase_space_middle_map(tau2,particle1,particle2,element,zeval1,zeval2,stages);
           element.map(tau1,particle1,particle2,zeval1,zeval2);
        }

    }


   /** A semiexplicit symplectic integrator for a general
    *  Hamiltonian, which does not require splitting,  based on:
    *
    *  B. Jayawardana and T. Ohsawa, "Semiexplicit symplectic
    *  integrators for non-separable Hamiltonian systems,"
    *  Math. Comput. 92, pp. 251-281 (2022).
    *
    * @param particle Particle phase space data in a 6-vector
    * @param tau Size of the step
    * @param element Element defining the two maps associated with H_1 and H_2
    * @param zeval Evaluation point in s
    * @param int_order Order used for symplectic integration (2, 4 or 6)
    * @param[out] stages if not null, record the middle of the stages
    * @return false if the implicit iteration did not converge
    */
    template <typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool semiexplicit_integrator_step(
        amrex::SmallVector<amrex::ParticleReal, 6, 1> & particle,
        amrex::ParticleReal const tau,
        T_Element const & element,
        amrex::ParticleReal const zeval,
        int const int_order,
        SemiexplicitStages * stages = nullptr
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        // Parameters defining the implicit iteration loop: the defect cannot
        // drop below the round-off of the phase space vector
        amrex::ParticleReal const tolerance = amrex::max(1.0e-12_prt,
            64_prt * std::numeric_limits<amrex::ParticleReal>::epsilon()
                * std::sqrt((particle.transpose()*particle).trace()));
        int max_iterations = 100;

        // Initialize the perturbation vector
        amrex::SmallVector<amrex::ParticleReal, 6, 1> perturbation{};

        // Iteration loop (implicit step)
        for (int j = 0; j < max_iterations; j++) {

           // Create the extended phase space by creating two copies of the initial condition,
           // and applying the initial perturbation.
           amrex::SmallVector<amrex::ParticleReal, 6, 1> particle_copy1 = particle + perturbation;
           amrex::SmallVector<amrex::ParticleReal, 6, 1> particle_copy2 = particle - perturbation;

           // Apply the map for a step of size tau on the extended phase space.
           integrators::extended_phase_space_map(
              tau,particle_copy1,particle_copy2,element,zeval,int_order,stages);

           // Apply the final perturbation, and evaluate the defect (difference between copies)
           particle_copy1 = particle_copy1 + perturbation;
           particle_copy2 = particle_copy2 - perturbation;
           amrex::SmallVector<amrex::ParticleReal, 6, 1> defect = particle_copy1 - particle_copy2;

           // Use the defect to update the perturbation vector.  Here, we use the simplified
           // Newton approximation (23) from Buddhika et al.
           perturbation = perturbation - (1_prt/4_prt) * defect;

           // Compute the norm of the phase space vector defect
           amrex::ParticleReal defect_norm2 = (defect.transpose()*defect).trace();
           amrex::ParticleReal defect_norm = std::sqrt(defect_norm2);

           // Update particle phase space vector once the desired tolerance is reached.
           // The mean of the copies does not change to first order in the perturbation,
           // so that it is much closer to the converged result than either copy.
           if (defect_norm < tolerance) {
              particle = (particle_copy1 + particle_copy2) * 0.5_prt;
              return true;
           }
       }
       return false;
    }

   /** Integrate a non-separable Hamiltonian from zin to zout in nsteps
    *  steps of the semiexplicit symplectic integrator,
    *  @see semiexplicit_integrator_step.
    *
    * @param particle Particle phase space data in a 6-vector
    * @param zin Initial value of independent variable (z-location)
    * @param zout Final value of independent variable (z-location)
    * @param int_order Order used for symplectic integration (2, 4 or 6)
    * @param nsteps Number of integration steps
    * @param element Element defining the map on the extended phase space, and the
    *        domain in which particles can be tracked
    * @return false if a step did not converge, or if the particle left the domain
    */
    template <typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool symp_integrate_semiexplicit (
        amrex::SmallVector<amrex::ParticleReal, 6, 1> & particle,
        amrex::ParticleReal const zin,
        amrex::ParticleReal const zout,
        int const int_order,
        int const nsteps,
        T_Element const & element
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        // initialize numerical integration parameters
        amrex::ParticleReal const dz = (zout-zin)/nsteps;

        // initialize the value of the independent variable
        amrex::ParticleReal zeval = zin;

        // loop over integration steps
        for(int j=0; j < nsteps; ++j)
        {
            if (!element.in_domain(particle)) { return false; }
            if (!semiexplicit_integrator_step(particle,dz,element,zeval,int_order)) { return false; }
            zeval = zeval + dz;
        }
        return element.in_domain(particle);
    }

   /** Integrate a non-separable Hamiltonian from zin to zout in nsteps
    *  steps of the semiexplicit symplectic integrator, with spin included.
    *  The orbit is the one of @see symp_integrate_semiexplicit, and
    *  the spin has the same order of accuracy, @see SemiexplicitStages.
    *
    * @param particle Particle phase space data in a 6-vector
    * @param particle_spin Particle spin data in a 3-vector
    * @param zin Initial value of independent variable (z-location)
    * @param zout Final value of independent variable (z-location)
    * @param int_order Order used for symplectic integration (2, 4 or 6)
    * @param nsteps Number of integration steps
    * @param refpart Reference particle
    * @param element Element defining the map on the extended phase space, the
    *        map of the spin, and the domain in which particles can be tracked
    * @return false if a step did not converge, or if the particle left the domain
    */
    template <typename T_Element>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool symp_integrate_semiexplicit_spin (
        amrex::SmallVector<amrex::ParticleReal, 6, 1> & particle,
        amrex::SmallVector<amrex::ParticleReal, 3, 1> & particle_spin,
        amrex::ParticleReal const zin,
        amrex::ParticleReal const zout,
        int const int_order,
        int const nsteps,
        RefPart const & refpart,
        T_Element const & element
    )
    {
        // initialize numerical integration parameters
        amrex::ParticleReal const dz = (zout-zin)/nsteps;

        // initialize the value of the independent variable
        amrex::ParticleReal zeval = zin;

        // loop over integration steps
        for(int j=0; j < nsteps; ++j)
        {
            if (!element.in_domain(particle)) { return false; }
            SemiexplicitStages stages;
            if (!semiexplicit_integrator_step(particle,dz,element,zeval,int_order,&stages))
            {
                return false;
            }
            for (int i=0; i < stages.num; ++i)
            {
                element.spin_map(
                    stages.tau[i],stages.particle[i],particle_spin,stages.zeval[i],refpart);
            }
            zeval = zeval + dz;
        }
        return element.in_domain(particle);
    }


} // namespace impactx::integrators

#endif // IMPACTX_INTEGRATORS_H_
