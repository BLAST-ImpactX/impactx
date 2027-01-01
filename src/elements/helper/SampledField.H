/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_ELEMENTS_HELPER_SAMPLEDFIELD_H
#define IMPACTX_ELEMENTS_HELPER_SAMPLEDFIELD_H

#include <AMReX_Algorithm.H>
#include <AMReX_Array.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_INT.H>
#include <AMReX_REAL.H>
#include <AMReX_TrackedVector.H>

#include <array>
#include <cstddef>
#include <string>
#include <vector>


namespace impactx::elements
{
    /** The vector potential and its derivatives at a position */
    struct VectorPotential
    {
        amrex::ParticleReal ax;     //!< A_x
        amrex::ParticleReal ay;     //!< A_y
        amrex::ParticleReal daxdx;  //!< dA_x/dx
        amrex::ParticleReal daxdy;  //!< dA_x/dy
        amrex::ParticleReal daxdz;  //!< dA_x/dz
        amrex::ParticleReal daydx;  //!< dA_y/dx
        amrex::ParticleReal daydy;  //!< dA_y/dy
        amrex::ParticleReal daydz;  //!< dA_y/dz
        amrex::ParticleReal dazdx;  //!< dA_z/dx
        amrex::ParticleReal dazdy;  //!< dA_z/dy
    };

    /** Weights of the four cubic B-splines that contribute at a position along one direction */
    struct SplineWeights
    {
        int first;                                         //!< index of the first coefficient
        amrex::GpuArray<amrex::ParticleReal, 4> value;       //!< for the value
        amrex::GpuArray<amrex::ParticleReal, 4> derivative;  //!< for the derivative

        /** Weights at a position
         *
         * The stages of an integration step can leave the grid by a fraction of the step. There,
         * the spline continues with its outermost polynomial, for up to one cell.
         *
         * @param u position, from 0 at the first to n - 1 at the last sample
         * @param n number of samples; the spline has n + 2 coefficients
         * @param inv_h inverse of the distance of the samples
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        SplineWeights (amrex::ParticleReal u, int n, amrex::ParticleReal inv_h)
        {
            using namespace amrex::literals; // for _rt and _prt

            amrex::ParticleReal const w =
                amrex::Clamp(u, -1_prt, static_cast<amrex::ParticleReal>(n));
            // also keeps the index in range if the position is not a number
            first = amrex::Clamp(static_cast<int>(w), 0, n - 2);
            amrex::ParticleReal const v = w - static_cast<amrex::ParticleReal>(first);
            amrex::ParticleReal const q = 1_prt - v;

            constexpr amrex::ParticleReal sixth = 1_prt / 6_prt;
            value = {
                sixth * q * q * q,
                sixth * ((3_prt * v - 6_prt) * v * v + 4_prt),
                sixth * (((-3_prt * v + 3_prt) * v + 3_prt) * v + 1_prt),
                sixth * v * v * v
            };
            derivative = {
                -0.5_prt * inv_h * q * q,
                0.5_prt * inv_h * (3_prt * v - 4_prt) * v,
                0.5_prt * inv_h * ((-3_prt * v + 2_prt) * v + 1_prt),
                0.5_prt * inv_h * v * v
            };
        }
    };

    /** Non-owning view of the splines of a @see SampledField, for use in kernels
     *
     * Valid until the device data of the field is released or its owner is destroyed.
     */
    struct SampledFieldView
    {
        static constexpr int num_components = 3; //!< components of the vector potential

        amrex::ParticleReal const * coefficients = nullptr; //!< @see SampledField::m_coefficients
        amrex::GpuArray<int, 3> shape{};                    //!< number of samples in x, y and z
        amrex::GpuArray<amrex::ParticleReal, 3> first{};    //!< position of the first sample
        amrex::GpuArray<amrex::ParticleReal, 3> last{};     //!< position of the last sample
        amrex::GpuArray<amrex::ParticleReal, 3> inv_h{};    //!< inverse distance of the samples

        /** Is a transverse position on the grid?
         *
         * False if a position is not a number.
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        bool contains (amrex::ParticleReal x, amrex::ParticleReal y) const
        {
            return x >= first[0] && x <= last[0] && y >= first[1] && y <= last[1];
        }

        /** Interpolate the vector potential and its derivatives
         *
         * All are derivatives of the same smooth functions: a symplectic integrator stays
         * symplectic, and the field is free of divergence.
         *
         * @param x horizontal position in m
         * @param y vertical position in m
         * @param z longitudinal position in m, measured from the element center
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        VectorPotential
        operator() (amrex::ParticleReal x, amrex::ParticleReal y, amrex::ParticleReal z) const
        {
            SplineWeights const wx((x - first[0]) * inv_h[0], shape[0], inv_h[0]);
            SplineWeights const wy((y - first[1]) * inv_h[1], shape[1], inv_h[1]);
            SplineWeights const wz((z - first[2]) * inv_h[2], shape[2], inv_h[2]);

            amrex::Long const stride_x = amrex::Long(shape[1] + 2) * num_components;
            amrex::Long const stride_z = amrex::Long(shape[0] + 2) * stride_x;

            VectorPotential a{};
            for (int k = 0; k < 4; ++k)
            {
                // the splines in the plane k: values of Ax and Ay, derivatives of Ax, Ay and Az
                amrex::GpuArray<amrex::ParticleReal, num_components> f{};
                amrex::GpuArray<amrex::ParticleReal, num_components> dfdx{};
                amrex::GpuArray<amrex::ParticleReal, num_components> dfdy{};
                for (int i = 0; i < 4; ++i)
                {
                    amrex::ParticleReal const * const c = coefficients
                        + (wz.first + k) * stride_z
                        + (wx.first + i) * stride_x
                        + amrex::Long(wy.first) * num_components;
                    for (int n = 0; n < num_components; ++n)
                    {
                        amrex::ParticleReal line = 0;
                        amrex::ParticleReal dline = 0;
                        for (int j = 0; j < 4; ++j) {
                            line += wy.value[j] * c[j * num_components + n];
                            dline += wy.derivative[j] * c[j * num_components + n];
                        }
                        f[n] += wx.value[i] * line;
                        dfdx[n] += wx.derivative[i] * line;
                        dfdy[n] += wx.value[i] * dline;
                    }
                }

                a.ax += wz.value[k] * f[0];
                a.ay += wz.value[k] * f[1];
                a.daxdx += wz.value[k] * dfdx[0];
                a.daydx += wz.value[k] * dfdx[1];
                a.dazdx += wz.value[k] * dfdx[2];
                a.daxdy += wz.value[k] * dfdy[0];
                a.daydy += wz.value[k] * dfdy[1];
                a.dazdy += wz.value[k] * dfdy[2];
                a.daxdz += wz.derivative[k] * f[0];
                a.daydz += wz.derivative[k] * f[1];
            }
            return a;
        }
    };

    /** A static magnetic field, given by its samples on a uniform 3D grid
     *
     * The grid includes its boundaries. In z, it spans an element from its entrance to its exit.
     * In x and y, it is relative to the axis of the element, which it must contain.
     *
     * The field acts on particles through its vector potential A, which follows from integrals
     * of B along the lines of the grid, @see vector_potential, and is interpolated with cubic
     * B-splines in all directions. A depends on z only through B in the same plane, and its
     * transverse components vanish where Bz vanishes: outside of the field, canonical and
     * kinetic momenta are the same.
     *
     * An object does not change after its construction, so that copies of an element share it.
     */
    class SampledField
    {
    public:
        /** The components Bx, By and Bz
         *
         * Each one is empty (zero everywhere), or has nx * ny * nz values, where the index in z
         * runs fastest.
         */
        using Samples = std::array<std::vector<amrex::ParticleReal>, 3>;

        /** Number of samples per direction that the splines need at least */
        static constexpr int min_samples = 4;

        /** Create from samples
         *
         * @param shape number of samples (nx, ny, nz)
         * @param extent first and last position in x and in y, in m: (xmin, xmax, ymin, ymax)
         * @param b the components of the magnetic field
         */
        SampledField (
            std::array<int, 3> shape,
            std::array<amrex::ParticleReal, 4> extent,
            Samples b
        );

        /** Number of samples (nx, ny, nz) */
        [[nodiscard]] std::array<int, 3> const & shape () const { return m_shape; }

        /** First and last position in x and in y, in m: (xmin, xmax, ymin, ymax) */
        [[nodiscard]] std::array<amrex::ParticleReal, 4> const &
        extent () const { return m_extent; }

        /** The samples of the magnetic field */
        [[nodiscard]] Samples const & b () const { return m_b; }

        /** Prepare the splines for the use in kernels
         *
         * @param length distance of the first and the last sample in z, in m: must be positive
         */
        [[nodiscard]] SampledFieldView view (amrex::ParticleReal length) const;

        /** Release device memory; the samples and splines on the host are kept */
        void release_gpu () const { m_coefficients.release_gpu(); }

    private:
        /** Integrate the magnetic field in one plane of samples to a vector potential
         *
         * This is the average of the two vector potentials that follow from paths along x, then
         * y, and along y, then x, starting on the axis:
         *
         *   Ax = -1/2 int_0^y Bz(x,y') dy',  Ay = 1/2 int_0^x Bz(x',y) dx',
         *   Az = 1/2 [int_0^y (Bx(x,y') + Bx(0,y')) dy' - int_0^x (By(x',y) + By(x',0)) dx']
         *
         * Its curl is B, if the divergence of B is zero. For a uniform Bz, it is the potential
         * (-y, x, 0) Bz/2 of the solenoid elements.
         *
         * @param iz index of the plane
         * @param[out] a the components of the vector potential at the samples (nx, ny)
         */
        void vector_potential (int iz, std::array<std::vector<double>, 3> & a) const;

        /** Integral of a component from the axis along x or y, at the samples (nx, ny)
         *
         * @param component the samples of the component
         * @param along_x integrate in x, or in y?
         * @param iz index of the plane
         * @return the integral
         */
        [[nodiscard]] std::vector<double> line_integral (
            std::vector<amrex::ParticleReal> const & component,
            bool along_x,
            int iz
        ) const;

        std::array<int, 3> m_shape;                  //!< number of samples
        std::array<amrex::ParticleReal, 4> m_extent; //!< transverse extent in m
        Samples m_b;                                 //!< the samples

        /** B-spline coefficients of the components of the vector potential
         *
         * For each direction, a spline through n samples has n + 2 coefficients. The index of the
         * component runs fastest, followed by the ones in y, x and z.
         *
         * Mutable: the copy on the device is made on first use.
         */
        mutable amrex::Gpu::TrackedVector<amrex::ParticleReal> m_coefficients;
    };

    /** A sampled field from a file, @see read_sampled_field */
    struct SampledFieldFile
    {
        amrex::ParticleReal length; //!< distance of the first and last sample in z, in m
        SampledField field;         //!< the field in T
    };

    /** Read a static magnetic field from an openPMD file
     *
     * Reads the mesh "B" on a Cartesian grid from the first iteration in the file. This is the
     * layout of files with external fields for WarpX in 3D.
     *
     * @param openpmd_path path to the openPMD series as accepted by openPMD::Series
     * @return the field in SI units
     */
    SampledFieldFile read_sampled_field (std::string const & openpmd_path);

} // namespace impactx::elements

#endif // IMPACTX_ELEMENTS_HELPER_SAMPLEDFIELD_H
