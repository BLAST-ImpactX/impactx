/* Copyright 2022-2026 The ImpactX Community
 *
 * Authors: Axel Huebl, Chad Mitchell
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_PYTHON_ELEMENTMIXINS_H
#define IMPACTX_PYTHON_ELEMENTMIXINS_H

#include "pyImpactX.H"

#include <elements/All.H>

#include <AMReX_REAL.H>

#include <optional>
#include <stdexcept>
#include <string>


namespace impactx::python
{
    /** The Python properties of a C++ element mixin class
     *
     * An element has several mixin classes in C++, but a class bound with nanobind can have
     * only one bound base class. We thus bind the properties of a mixin on every element that
     * uses it. The classes in ``impactx.elements.mixin`` are abstract Python classes, which
     * know these elements as their (virtual) subclasses, @see init_element_mixins.
     *
     * Each specialization has the name of the mixin in Python and a function that adds its
     * properties to the Python class of an element.
     */
    template<typename T_Mixin>
    struct MixinBinding;

    template<>
    struct MixinBinding<elements::mixin::Named>
    {
        static constexpr char const * name = "Named";

        template<typename T_PyClass>
        static void def (T_PyClass & cl)
        {
            using Element = typename T_PyClass::Type;
            cl
                .def_prop_rw("name",
                    [](Element const & el) -> std::optional<std::string> {
                        return el.has_name() ? std::optional<std::string>{el.name()} : std::nullopt;
                    },
                    [](Element & el, std::string const & new_name) { el.set_name(new_name); },
                    "user-defined and not necessarily unique name, None if not set"
                )
                .def_prop_ro("has_name",
                    [](Element const & el) { return el.has_name(); },
                    "true if the element has a name"
                )
            ;
        }
    };

    template<>
    struct MixinBinding<elements::mixin::Thick>
    {
        static constexpr char const * name = "Thick";

        template<typename T_PyClass>
        static void def (T_PyClass & cl)
        {
            using Element = typename T_PyClass::Type;
            cl
                .def_prop_rw("ds",
                    [](Element const & el) { return el.m_ds; },
                    [](Element & el, amrex::ParticleReal ds) { el.m_ds = ds; },
                    "segment length in m"
                )
                .def_prop_rw("nslice",
                    [](Element const & el) { return el.m_nslice; },
                    [](Element & el, int nslice) {
                        if (nslice <= 0) {
                            throw std::invalid_argument("Thick: nslice must be > 0!");
                        }
                        el.m_nslice = nslice;
                    },
                    "number of slices used for the application of space charge"
                )
            ;
        }
    };

    template<>
    struct MixinBinding<elements::mixin::Thin>
    {
        static constexpr char const * name = "Thin";

        template<typename T_PyClass>
        static void def (T_PyClass & cl)
        {
            using Element = typename T_PyClass::Type;
            cl
                .def_prop_ro("ds",
                    [](Element const & el) { return el.ds(); },
                    "segment length in m"
                )
                .def_prop_ro("nslice",
                    [](Element const & el) { return el.nslice(); },
                    "number of slices used for the application of space charge"
                )
            ;
        }
    };

    template<>
    struct MixinBinding<elements::mixin::Alignment>
    {
        static constexpr char const * name = "Alignment";

        template<typename T_PyClass>
        static void def (T_PyClass & cl)
        {
            using Element = typename T_PyClass::Type;
            cl
                .def_prop_rw("dx",
                    [](Element const & el) { return el.dx(); },
                    [](Element & el, amrex::ParticleReal dx) { el.m_dx = dx; },
                    "horizontal translation error in m"
                )
                .def_prop_rw("dy",
                    [](Element const & el) { return el.dy(); },
                    [](Element & el, amrex::ParticleReal dy) { el.m_dy = dy; },
                    "vertical translation error in m"
                )
                .def_prop_rw("rotation",
                    [](Element const & el) { return el.rotation(); },
                    [](Element & el, amrex::ParticleReal rotation_degree) {
                        el.m_rotation = rotation_degree * elements::mixin::Alignment::degree2rad;
                    },
                    "rotation error in the transverse plane in degree"
                )
            ;
        }
    };

    template<>
    struct MixinBinding<elements::mixin::PipeAperture>
    {
        static constexpr char const * name = "PipeAperture";

        template<typename T_PyClass>
        static void def (T_PyClass & cl)
        {
            using Element = typename T_PyClass::Type;
            cl
                .def_prop_rw("aperture_x",
                    [](Element const & el) { return el.aperture_x(); },
                    [](Element & el, amrex::ParticleReal aperture_x) { el.set_aperture_x(aperture_x); },
                    "horizontal aperture in m; zero or less removes the aperture restriction"
                )
                .def_prop_rw("aperture_y",
                    [](Element const & el) { return el.aperture_y(); },
                    [](Element & el, amrex::ParticleReal aperture_y) { el.set_aperture_y(aperture_y); },
                    "vertical aperture in m; zero or less removes the aperture restriction"
                )
            ;
        }
    };

    template<>
    struct MixinBinding<elements::mixin::RepeatedMask>
    {
        static constexpr char const * name = "RepeatedMask";

        template<typename T_PyClass>
        static void def (T_PyClass & cl)
        {
            using Element = typename T_PyClass::Type;
            cl
                .def_prop_rw("repeat_x",
                    [](Element const & el) { return el.repeat_x(); },
                    [](Element & el, amrex::ParticleReal repeat_x) { el.set_repeat_x(repeat_x); },
                    "horizontal period for repeated aperture masking in m; zero disables the repetition"
                )
                .def_prop_rw("repeat_y",
                    [](Element const & el) { return el.repeat_y(); },
                    [](Element & el, amrex::ParticleReal repeat_y) { el.set_repeat_y(repeat_y); },
                    "vertical period for repeated aperture masking in m; zero disables the repetition"
                )
                .def_prop_rw("shift_odd_x",
                    [](Element const & el) { return el.shift_odd_x(); },
                    [](Element & el, bool shift_odd_x) { el.set_shift_odd_x(shift_odd_x); },
                    "for hexagonal/triangular mask patterns: horizontal shift of every 2nd (odd) vertical "
                    "period by repeat_x / 2. Requires repeat_x and repeat_y. Use alignment offsets dx,dy "
                    "to move whole mask as needed."
                )
                .def("set_repeat",
                    [](Element & el, amrex::ParticleReal repeat_x, amrex::ParticleReal repeat_y, bool shift_odd_x) {
                        el.set_repeat(repeat_x, repeat_y, shift_odd_x);
                    },
                    nb::arg("repeat_x"), nb::arg("repeat_y"), nb::arg("shift_odd_x"),
                    "Set the periods and the odd-row shift at once.\n\n"
                    "They are validated together and applied as one step, so a rejected update\n"
                    "leaves the element unchanged."
                )
            ;
        }
    };

    /** Create the abstract mixin classes in ``impactx.elements.mixin``
     *
     * @param mixin_module the Python module to add the classes to
     */
    void init_element_mixins (nb::module_ & mixin_module);

    /** Create the Python class of a lattice element
     *
     * @tparam T_Element the C++ class of the element
     * @tparam T_Mixins the mixin classes of the element to expose in Python
     * @param elements_module the Python module ``impactx.elements``
     * @param name the name of the element in Python
     * @param extra further nanobind class annotations
     */
    template<typename T_Element, typename... T_Mixins, typename... T_Extra>
    nb::class_<T_Element>
    bind_element (nb::module_ & elements_module, char const * name, T_Extra const &... extra)
    {
        // The signature is what type checkers, IDEs and the documentation see
        std::string bases;
        ((bases += (bases.empty() ? "mixin." : ", mixin.") + std::string(MixinBinding<T_Mixins>::name)), ...);
        std::string const signature = "class " + std::string(name) + "(" + bases + ")";

        nb::class_<T_Element> cl(
            elements_module, name,
            nb::sig(signature.c_str()), nb::is_weak_referenceable(), extra...
        );
        (MixinBinding<T_Mixins>::def(cl), ...);

        nb::object const mixin_module = elements_module.attr("mixin");
        (mixin_module.attr(MixinBinding<T_Mixins>::name).attr("register")(cl), ...);
        return cl;
    }
} // namespace impactx::python

#endif // IMPACTX_PYTHON_ELEMENTMIXINS_H
