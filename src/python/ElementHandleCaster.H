/* Copyright 2022-2026 The ImpactX Community
 *
 * Authors: Axel Huebl, Chad Mitchell
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_PYTHON_ELEMENTHANDLECASTER_H
#define IMPACTX_PYTHON_ELEMENTHANDLECASTER_H

#include <elements/helper/Handle.H>

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>

#include <memory>
#include <string>
#include <type_traits>
#include <variant>


namespace impactx::python
{
    /** Deleter of an element that lives inside a Python object: releases that object
     *
     * An element created in Python is part of its Python object. Sharing the element thus
     * means to keep the Python object alive, which also preserves everything that only
     * exists there: a Python subclass, its ``__dict__`` and its callbacks.
     */
    struct PythonOwner
    {
        PyObject * object;

        void operator() (void const *) const noexcept
        {
            // acquires the GIL; does nothing after the interpreter was shut down
            if (nanobind::detail::cleanup_guard const guard{}) { Py_DECREF(object); }
        }
    };

    /** Share the element of a Python object, which stays alive as long as the share */
    template<typename T_Element>
    std::shared_ptr<T_Element> share (T_Element * element, nanobind::handle object)
    {
        return std::shared_ptr<T_Element>(element, PythonOwner{object.inc_ref().ptr()});
    }

    /** The Python object that a handle keeps alive, or an invalid handle if there is none
     *
     * There is none for elements that were created in C++, e.g., parsed from an inputs file.
     */
    inline nanobind::handle python_owner (elements::ElementHandle const & handle) noexcept
    {
        return std::visit(
            [](auto const & el) {
                auto const * const owner = std::get_deleter<PythonOwner>(el);
                return nanobind::handle(owner ? owner->object : nullptr);
            },
            handle
        );
    }

    /** Copy a handle for another lattice position
     *
     * The copy holds a reference to the Python object of its own instead of sharing one with
     * the original. Python's garbage collector relies on this, @see traverse_lattice.
     */
    inline elements::ElementHandle copy_handle (elements::ElementHandle const & handle)
    {
        nanobind::handle const owner = python_owner(handle);
        if (!owner.is_valid()) { return handle; }
        return std::visit(
            [&owner](auto const & el) { return elements::ElementHandle{share(el.get(), owner)}; },
            handle
        );
    }

    /** Share the element that a Python object wraps
     *
     * The handle refers to that very object, not to a copy of it, which is what lets a
     * lattice entry and a Python variable denote the same element.
     *
     * The dispatch is generated from ``KnownElements``: adding an element type to that
     * variant extends this automatically.
     *
     * @param[in] object any Python object
     * @param[out] handle the share, unchanged if the object is not a lattice element
     * @return true if the object is a lattice element
     */
    template<typename... T_Elements>
    bool try_share (
        nanobind::handle object,
        elements::ElementHandle & handle,
        std::variant<T_Elements...> const * /* tag */
    )
    {
        auto const try_alternative = [&](auto const * tag) {
            using Element = std::remove_const_t<std::remove_pointer_t<decltype(tag)>>;
            if (!nanobind::isinstance<Element>(object)) { return false; }
            // a subclass can forget to call our constructor
            if (!nanobind::inst_ready(object)) { return false; }
            handle = share(nanobind::inst_ptr<Element>(object), object);
            return true;
        };
        // One probe per alternative until it matches, so cost depends on where the element sits
        // in `KnownElements`. A type map built from this same pack would avoid this, with no
        // second place to register a type.
        return (try_alternative(static_cast<T_Elements const *>(nullptr)) || ...);
    }

    /** @see try_share */
    inline bool try_share (nanobind::handle object, elements::ElementHandle & handle)
    {
        return try_share(object, handle, static_cast<elements::KnownElements const *>(nullptr));
    }

    /** Share the element that a Python object wraps, @see try_share
     *
     * Throws a TypeError if the object is not a lattice element.
     */
    inline elements::ElementHandle element_from_python (nanobind::handle object)
    {
        elements::ElementHandle handle;
        if (!try_share(object, handle))
        {
            std::string const msg = "Lattice: expected a lattice element, got '" +
                nanobind::cast<std::string>(object.type().attr("__name__")) + "'";
            throw nanobind::type_error(msg.c_str());
        }
        return handle;
    }
} // namespace impactx::python


namespace nanobind::detail
{
    /** Pass lattice elements between C++ and Python without copying them */
    template<>
    struct type_caster<impactx::elements::ElementHandle>
    {
        template<typename T_Variant> struct Names;
        template<typename... T_Elements> struct Names<std::variant<T_Elements...>>
        {
            static constexpr auto value = union_name(make_caster<T_Elements>::Name...);
        };

        NB_TYPE_CASTER(
            impactx::elements::ElementHandle,
            Names<impactx::elements::KnownElements>::value
        )

        bool from_python (handle src, uint32_t /* flags */, cleanup_list * /* cleanup */) noexcept
        {
            return impactx::python::try_share(src, value);
        }

        static handle from_cpp (
            impactx::elements::ElementHandle const & src,
            rv_policy policy,
            cleanup_list * cleanup
        ) noexcept
        {
            return std::visit(
                [&](auto const & el) {
                    return make_caster<decltype(el)>::from_cpp(el, policy, cleanup);
                },
                src
            );
        }
    };
} // namespace nanobind::detail

#endif // IMPACTX_PYTHON_ELEMENTHANDLECASTER_H
