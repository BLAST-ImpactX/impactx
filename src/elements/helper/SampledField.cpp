/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#include "SampledField.H"

#ifdef ImpactX_USE_OPENPMD
#   include <openPMD/openPMD.hpp>
namespace io = openPMD;
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <utility>


namespace impactx::elements
{
namespace
{
    /** A cubic spline through a line of samples at the positions 0, 1, ..., n-1
     *
     * The spline has continuous first and second derivatives. Its ends are not-a-knot, so that
     * a field that is cut by the boundary of the grid is not forced to a vanishing curvature.
     */
    class LineSpline
    {
    public:
        /** Allocate for a number of samples, which must be >= 4 */
        explicit LineSpline (int n)
          : m_n(n), m_f(n), m_m(n), m_c(n, 0.0), m_int(n)
        {
            // factors for the elimination in the tridiagonal system, for the rows 2 to n - 3
            for (int i = 2; i <= n - 3; ++i) {
                m_c[i] = 1.0 / (4.0 - (i == 2 ? 0.0 : m_c[i-1]));
            }
        }

        /** The samples; call @see update after a change */
        std::vector<double> & samples () { return m_f; }

        /** Find the second derivatives m at the samples: m[i-1] + 4 m[i] + m[i+1] = r[i] */
        void update ()
        {
            auto & m = m_m;
            int const n = m_n;
            auto const r = [this] (int i) {
                return 6.0 * ((m_f[i-1] - m_f[i]) + (m_f[i+1] - m_f[i]));
            };
            // not-a-knot: m[0] = 2 m[1] - m[2], so that 6 m[1] = r[1]; likewise at the end
            m[1] = r(1) / 6.0;
            m[n-2] = r(n-2) / 6.0;
            for (int i = 2; i <= n - 3; ++i) {
                double rhs = r(i) - m[i-1];
                if (i == n - 3) { rhs -= m[n-2]; }
                m[i] = rhs * m_c[i];
            }
            for (int i = n - 4; i >= 2; --i) {
                m[i] -= m_c[i] * m[i+1];
            }
            m[0] = 2.0 * m[1] - m[2];
            m[n-1] = 2.0 * m[n-2] - m[n-3];
        }

        /** Value at a position */
        [[nodiscard]] double value (double u) const
        {
            int const i = std::clamp(static_cast<int>(u), 0, m_n - 2);
            double const v = u - i;
            double const w = 1.0 - v;
            return w * m_f[i] + v * m_f[i+1] +
                ((w*w*w - w) * m_m[i] + (v*v*v - v) * m_m[i+1]) / 6.0;
        }

        /** Integral from a position to all samples */
        std::vector<double> const & integral_from (double u0)
        {
            m_int[0] = 0.0;
            for (int i = 1; i < m_n; ++i) {
                m_int[i] = m_int[i-1] + 0.5 * (m_f[i-1] + m_f[i]) - (m_m[i-1] + m_m[i]) / 24.0;
            }
            // from the sample before u0 to u0
            int const i = std::clamp(static_cast<int>(u0), 0, m_n - 2);
            double const v = u0 - i;
            double const w = 1.0 - v;
            double const start = m_int[i] +
                0.5 * (1.0 - w*w) * m_f[i] + 0.5 * v*v * m_f[i+1] +
                ((0.25 * (1.0 - w*w*w*w) - 0.5 * (1.0 - w*w)) * m_m[i] +
                 (0.25 * v*v*v*v - 0.5 * v*v) * m_m[i+1]) / 6.0;
            for (auto & value : m_int) { value -= start; }
            return m_int;
        }

        /** Coefficients of the cubic B-splines, which are centered at -1, 0, ..., n
         *
         * @param[out] c first of the n + 2 coefficients
         * @param stride distance of the coefficients in memory
         */
        void coefficients (double * c, std::size_t stride) const
        {
            auto const inner = [this] (int i) { return m_f[i] - m_m[i] / 6.0; };
            c[0] = 2.0 * inner(0) - inner(1) + m_m[0];
            for (int i = 0; i < m_n; ++i) {
                c[(i + 1) * stride] = inner(i);
            }
            c[(m_n + 1) * stride] = 2.0 * inner(m_n - 1) - inner(m_n - 2) + m_m[m_n - 1];
        }

    private:
        int m_n; //!< number of samples
        std::vector<double> m_f; //!< samples
        std::vector<double> m_m; //!< second derivatives at the samples
        std::vector<double> m_c; //!< elimination factors
        std::vector<double> m_int; //!< integrals to the samples
    };

    /** Position of the axis on the grid, in units of the distance of samples */
    double
    axis_position (amrex::ParticleReal first, amrex::ParticleReal last, int n)
    {
        return -double(first) / (double(last) - double(first)) * (n - 1);
    }

    /** Is a number finite?
     *
     * Checks the bits of the exponent: with fast-math options, compilers assume that all numbers
     * are finite and remove calls of std::isfinite.
     */
    bool
    is_finite (double value)
    {
        std::uint64_t bits = 0;
        static_assert(sizeof(bits) == sizeof(value));
        std::memcpy(&bits, &value, sizeof(bits));
        constexpr std::uint64_t exponent = 0x7ff;
        return ((bits >> 52) & exponent) != exponent;
    }
} // namespace

    SampledField::SampledField (
        std::array<int, 3> shape,
        std::array<amrex::ParticleReal, 4> extent,
        Samples b
    )
      : m_shape(shape), m_extent(extent), m_b(std::move(b))
    {
        auto const [nx, ny, nz] = m_shape;

        bool any = false;
        for (auto const & component : m_b) {
            if (component.empty()) { continue; }
            any = true;
            std::size_t const num = std::size_t(nx) * std::size_t(ny) * std::size_t(nz);
            if (component.size() != num) {
                throw std::invalid_argument(
                    "SampledField: a component has " + std::to_string(component.size()) +
                    " samples, expected nx * ny * nz = " + std::to_string(num) + "!");
            }
            if (!std::all_of(component.begin(), component.end(), is_finite)) {
                throw std::invalid_argument("SampledField: there are samples that are not finite!");
            }
        }
        if (!any) {
            throw std::invalid_argument("SampledField: needs at least one field component!");
        }
        if (std::min({nx, ny, nz}) < min_samples) {
            throw std::invalid_argument(
                "SampledField: needs at least " + std::to_string(min_samples) +
                " samples in each direction!");
        }
        for (int d = 0; d < 2; ++d) {
            auto const first = m_extent[2*d];
            auto const last = m_extent[2*d + 1];
            if (!is_finite(first) || !is_finite(last) || !(first < last) || first > 0 || last < 0) {
                throw std::invalid_argument(
                    "SampledField: the grid must be ascending and contain the axis x = y = 0!");
            }
        }

        // B-splines in x and y in each plane of samples, in double precision
        constexpr int nc = SampledFieldView::num_components;
        std::size_t const stride_x = std::size_t(ny + 2) * nc;
        std::size_t const stride_z = std::size_t(nx + 2) * stride_x;
        std::vector<double> coefficients(stride_z * std::size_t(nz + 2), 0.0);
        LineSpline line_x(nx);
        LineSpline line_y(ny);
        std::vector<double> in_y(std::size_t(nx) * std::size_t(ny + 2));
        std::array<std::vector<double>, nc> a;
        for (auto & component : a) { component.resize(std::size_t(nx) * std::size_t(ny)); }

        for (int iz = 0; iz < nz; ++iz)
        {
            vector_potential(iz, a);
            for (int c = 0; c < nc; ++c)
            {
                for (int ix = 0; ix < nx; ++ix) {
                    std::copy_n(&a[c][std::size_t(ix) * ny], ny, line_y.samples().begin());
                    line_y.update();
                    line_y.coefficients(&in_y[std::size_t(ix) * (ny + 2)], 1);
                }
                for (int j = 0; j < ny + 2; ++j) {
                    for (int ix = 0; ix < nx; ++ix) {
                        line_x.samples()[ix] = in_y[std::size_t(ix) * (ny + 2) + j];
                    }
                    line_x.update();
                    line_x.coefficients(
                        &coefficients[std::size_t(iz) * stride_z + std::size_t(j) * nc + c],
                        stride_x);
                }
            }
        }

        // B-splines in z
        LineSpline line_z(nz);
        for (std::size_t i = 0; i < stride_z; ++i) {
            for (int iz = 0; iz < nz; ++iz) {
                line_z.samples()[iz] = coefficients[std::size_t(iz) * stride_z + i];
            }
            line_z.update();
            line_z.coefficients(coefficients.data() + i, stride_z);
        }

        m_coefficients.host().assign(coefficients.begin(), coefficients.end());
    }

    SampledFieldView
    SampledField::view (amrex::ParticleReal length) const
    {
        auto const [nx, ny, nz] = m_shape;
        auto const [xmin, xmax, ymin, ymax] = m_extent;
        if (!(length > 0)) {
            throw std::invalid_argument("SampledField: the length (ds) must not be zero!");
        }

        SampledFieldView v;
        v.coefficients = m_coefficients.device_const().data();
        v.shape = {nx, ny, nz};
        v.first = {xmin, ymin, -length / 2};
        v.last = {xmax, ymax, length / 2};
        for (int d = 0; d < 3; ++d) {
            auto const num_cells = static_cast<amrex::ParticleReal>(v.shape[d] - 1);
            v.inv_h[d] = num_cells / (v.last[d] - v.first[d]);
        }
        return v;
    }

    std::vector<double>
    SampledField::line_integral (
        std::vector<amrex::ParticleReal> const & component,
        bool along_x,
        int iz
    ) const
    {
        int const nx = m_shape[0];
        int const ny = m_shape[1];
        int const nz = m_shape[2];

        // the direction of the integral, and the other one
        int const n = along_x ? nx : ny;
        int const num_lines = along_x ? ny : nx;
        std::size_t const stride = along_x ? ny : 1;
        std::size_t const line_stride = along_x ? 1 : ny;
        amrex::ParticleReal const first = m_extent[along_x ? 0 : 2];
        amrex::ParticleReal const last = m_extent[along_x ? 1 : 3];
        double const axis = axis_position(first, last, n);
        double const h = (double(last) - double(first)) / (n - 1);

        LineSpline line(n);
        std::vector<double> integral(std::size_t(nx) * ny);
        for (int l = 0; l < num_lines; ++l) {
            for (int i = 0; i < n; ++i) {
                line.samples()[i] = component[(l * line_stride + i * stride) * nz + iz];
            }
            line.update();
            auto const & values = line.integral_from(axis);
            for (int i = 0; i < n; ++i) {
                integral[l * line_stride + i * stride] = h * values[i];
            }
        }
        return integral;
    }

    void
    SampledField::vector_potential (int iz, std::array<std::vector<double>, 3> & a) const
    {
        auto const & [bx, by, bz] = m_b;
        int const nx = m_shape[0];
        int const ny = m_shape[1];
        for (auto & component : a) { std::fill(component.begin(), component.end(), 0.0); }

        if (!bz.empty()) {
            auto const along_y = line_integral(bz, false, iz);
            auto const along_x = line_integral(bz, true, iz);
            for (std::size_t i = 0; i < along_x.size(); ++i) {
                a[0][i] = -0.5 * along_y[i];
                a[1][i] = 0.5 * along_x[i];
            }
        }
        if (!bx.empty()) {
            // along y at x, and along y on the axis
            auto const integral = line_integral(bx, false, iz);
            double const x0 = axis_position(m_extent[0], m_extent[1], nx);
            LineSpline line(nx);
            for (int iy = 0; iy < ny; ++iy) {
                for (int ix = 0; ix < nx; ++ix) {
                    line.samples()[ix] = integral[std::size_t(ix) * ny + iy];
                }
                line.update();
                double const on_axis = line.value(x0);
                for (int ix = 0; ix < nx; ++ix) {
                    std::size_t const i = std::size_t(ix) * ny + iy;
                    a[2][i] += 0.5 * (integral[i] + on_axis);
                }
            }
        }
        if (!by.empty()) {
            // along x at y, and along x on the axis
            auto const integral = line_integral(by, true, iz);
            double const y0 = axis_position(m_extent[2], m_extent[3], ny);
            LineSpline line(ny);
            for (int ix = 0; ix < nx; ++ix) {
                std::size_t const i = std::size_t(ix) * ny;
                std::copy_n(&integral[i], ny, line.samples().begin());
                line.update();
                double const on_axis = line.value(y0);
                for (int iy = 0; iy < ny; ++iy) {
                    a[2][i + iy] -= 0.5 * (integral[i + iy] + on_axis);
                }
            }
        }
    }

    // The layout of the file is the one of "Source/Initialization/ExternalField.cpp" in WarpX.
    SampledFieldFile
    read_sampled_field ([[maybe_unused]] std::string const & openpmd_path)
    {
#ifdef ImpactX_USE_OPENPMD
        auto const error = [&openpmd_path] (std::string const & message) {
            return std::runtime_error("Field in " + openpmd_path + ": " + message);
        };

        // every MPI rank reads the file on its own, which also works before AMReX is initialized
        auto series = io::Series(openpmd_path, io::Access::READ_ONLY);
        if (series.iterations.empty()) { throw error("no iteration found"); }
        io::Iteration iteration = series.iterations.begin()->second;

        // all values of a component, in the order of the file
        auto const load = [&series] (io::MeshRecordComponent & component) {
            io::Extent const extent = component.getExtent();
            std::size_t num = 1;
            for (auto const n : extent) { num *= n; }
            std::vector<double> data;
            auto const load_as = [&] (auto value) {
                auto const chunk = component.loadChunk<decltype(value)>();
                series.flush();
                data.assign(chunk.get(), chunk.get() + num);
            };
            if (component.getDatatype() == io::Datatype::FLOAT) {
                load_as(float(0));
            } else {
                load_as(double(0));
            }
            return data;
        };
        // files can have a mesh for a field that is zero, such as E for a magnet
        auto const is_zero = [] (std::vector<double> const & data) {
            return std::all_of(data.begin(), data.end(), [] (double f) { return f == 0.0; });
        };

        if (iteration.meshes.contains("E")) {
            for (auto & [name, component] : iteration.meshes["E"]) {
                if (!is_zero(load(component))) { throw error("electric fields are not supported"); }
            }
        }
        if (!iteration.meshes.contains("B")) { throw error("no mesh B found"); }
        io::Mesh mesh = iteration.meshes["B"];
        if (mesh.geometry() != io::Mesh::Geometry::cartesian) {
            throw error("the mesh B is not Cartesian");
        }

        // the grid, sorted from the order in the file to x, y, z
        std::vector<std::string> const labels = mesh.axisLabels();
        std::vector<double> const mesh_spacing = mesh.gridSpacing<double>();
        std::vector<double> const mesh_offset = mesh.gridGlobalOffset();
        std::array<int, 3> axis{};  // position of x, y and z in the extent of the data
        std::array<double, 3> first{};
        std::array<double, 3> spacing{};
        for (int d = 0; d < 3; ++d) {
            auto const it = std::find(labels.begin(), labels.end(), std::string(1, "xyz"[d]));
            if (labels.size() != 3 || it == labels.end()) {
                throw error("the mesh B does not have the axes x, y and z");
            }
            int const label = static_cast<int>(it - labels.begin());
            spacing[d] = mesh_spacing.at(label) * mesh.gridUnitSI();
            first[d] = mesh_offset.at(label) * mesh.gridUnitSI();
            // files of Fortran codes list the attributes of the axes in inverse order
            bool const inverse = mesh.dataOrder() == io::Mesh::DataOrder::F;
            axis[d] = inverse ? 2 - label : label;
        }

        std::array<int, 3> shape = {0, 0, 0};
        SampledField::Samples b;
        for (int c = 0; c < 3; ++c)
        {
            std::string const name(1, "xyz"[c]);
            if (!mesh.contains(name)) { continue; }
            io::MeshRecordComponent component = mesh[name];
            for (auto const position : component.position<double>()) {
                if (position != 0.0) {
                    throw error("the components of B must be on the grid points");
                }
            }
            io::Extent const extent = component.getExtent();
            if (extent.size() != 3) { throw error("the mesh B does not have three dimensions"); }
            std::array<int, 3> n{};
            for (int d = 0; d < 3; ++d) { n[d] = static_cast<int>(extent[axis[d]]); }
            if (shape != std::array<int, 3>{0, 0, 0} && n != shape) {
                throw error("the components of B must be on the same grid");
            }
            shape = n;

            std::vector<double> const data = load(component);
            if (is_zero(data)) { continue; }

            // sort from the order in the file to z running fastest
            std::array<std::size_t, 3> const stride = {extent[1] * extent[2], extent[2], 1};
            double const unit = component.unitSI();
            b[c].resize(data.size());
            std::size_t i = 0;
            for (std::size_t ix = 0; ix < std::size_t(n[0]); ++ix) {
                for (std::size_t iy = 0; iy < std::size_t(n[1]); ++iy) {
                    for (std::size_t iz = 0; iz < std::size_t(n[2]); ++iz, ++i) {
                        b[c][i] = static_cast<amrex::ParticleReal>(unit * data[
                            ix * stride[axis[0]] + iy * stride[axis[1]] + iz * stride[axis[2]]]);
                    }
                }
            }
        }
        if (b[0].empty() && b[1].empty() && b[2].empty()) { throw error("the mesh B is zero"); }

        auto const last = [&] (int d) { return first[d] + (shape[d] - 1) * spacing[d]; };
        return {
            static_cast<amrex::ParticleReal>((shape[2] - 1) * spacing[2]),
            SampledField(
                shape,
                {
                    static_cast<amrex::ParticleReal>(first[0]),
                    static_cast<amrex::ParticleReal>(last(0)),
                    static_cast<amrex::ParticleReal>(first[1]),
                    static_cast<amrex::ParticleReal>(last(1))
                },
                std::move(b))
        };
#else
        throw std::runtime_error(
            "read_sampled_field: ImpactX was compiled without openPMD support");
#endif
    }

} // namespace impactx::elements
