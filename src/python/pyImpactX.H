/* Copyright 2022-2026 The ImpactX Community
 *
 * This header is used to centrally define classes that shall not violate the
 * C++ one-definition-rule (ODR) for various Python translation units.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_PYIMPACTX_H
#define IMPACTX_PYIMPACTX_H

#include <cstdio>  // nanobind 3.1.0 misses this include

#include <nanobind/nanobind.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/function.h>
#include <nanobind/stl/list.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/unordered_map.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>

#include <ImpactX.H>
#include <elements/All.H>

#include <functional>
#include <string>
#include <unordered_map>

namespace nb = nanobind;
using namespace impactx;

using ImpactXHooks = std::unordered_map<std::string, std::function<void(ImpactX *)>>;
NB_MAKE_OPAQUE(ImpactXHooks)

#include "ElementHandleCaster.H"


namespace impactx::python
{
    /** Issue a Python warning
     *
     * @param message the text of the warning
     * @param category the Python warning class, e.g., PyExc_DeprecationWarning
     * @param stack_level 1 is the Python line that calls the binding, 2 is its caller
     */
    inline void warn (char const * message, PyObject * category, int stack_level)
    {
        // non-zero if a filter turns the warning into an exception
        if (PyErr_WarnEx(category, message, stack_level) != 0) { throw nb::python_error(); }
    }

    /** Position of the attribute dictionary inside the Python objects of a bound class
     *
     * Zero if the class has no such dictionary. Python classes that derive from T inherit it.
     *
     * @tparam T the bound C++ class
     */
    template<typename T>
    inline Py_ssize_t attributes_offset = 0;

    /** Store the position of the attribute dictionary for the garbage collector hooks of a class
     *
     * Call this once after binding a class that uses visit_attributes and clear_attributes. The
     * stable Python ABI does not give access to this value from C, and the hooks themselves must
     * not call into Python.
     */
    template<typename T_PyClass>
    void register_attributes (T_PyClass const & cl)
    {
        attributes_offset<typename T_PyClass::Type> = nb::cast<Py_ssize_t>(cl.attr("__dictoffset__"));
    }

    /** Show the cyclic garbage collector the type and the attributes of a Python object
     *
     * A class with its own ``Py_tp_traverse`` slot calls this first and then visits the Python
     * objects that its C++ members hold, if ``nb::inst_ready``.
     *
     * @tparam T the bound C++ class, @see register_attributes
     */
    template<typename T>
    int visit_attributes (PyObject * self, visitproc visit, void * arg)
    {
        Py_VISIT(Py_TYPE(self));
        Py_ssize_t const offset = attributes_offset<T>;
        if (offset > 0) { Py_VISIT(*reinterpret_cast<PyObject **>(reinterpret_cast<char *>(self) + offset)); }
        return 0;
    }

    /** Remove the attributes of a Python object to break a reference cycle, @see visit_attributes */
    template<typename T>
    void clear_attributes (PyObject * self)
    {
        Py_ssize_t const offset = attributes_offset<T>;
        if (offset > 0) { Py_CLEAR(*reinterpret_cast<PyObject **>(reinterpret_cast<char *>(self) + offset)); }
    }

    /** Placeholder for the ``__init__`` slot of a class, never called
     *
     * nanobind calls the C++ constructors of a class directly, which skips an ``__init__`` that
     * was assigned to the class in Python. With this slot, Python looks up ``__init__`` instead.
     * Needed for the classes that we extend in ``impactx/extensions/``.
     */
    inline int init_placeholder (PyObject *, PyObject *, PyObject *)
    {
        PyErr_SetString(PyExc_RuntimeError, "ImpactX: class without a constructor");
        return -1;
    }

    /** nanobind type slots for a class with an ``__init__`` that is replaced in Python */
    inline PyType_Slot replaceable_init[] = {
        {Py_tp_init, reinterpret_cast<void *>(init_placeholder)},
        {0, nullptr}
    };
} // namespace impactx::python

#endif // IMPACTX_PYIMPACTX_H
