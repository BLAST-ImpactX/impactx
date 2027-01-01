/* Copyright 2022-2026 The ImpactX Community
 *
 * Authors: Axel Huebl, Eric G. Stern
 * License: BSD-3-Clause-LBNL
 */
#include "pyImpactX.H"
#include "Lattice.H"

#include <diagnostics/LinearMap.H>
#include <elements/All.H>
#include <elements/mixin/lineartransport.H>
#include <elements/transformation/Insert.H>
#include <particles/CovarianceMatrix.H>
#include <particles/ReferenceParticle.H>

#include <algorithm>
#include <cstddef>
#include <string>
#include <utility>
#include <variant>
#include <vector>

using namespace impactx;

namespace
{
    using impactx::python::copy_handle;
    using impactx::python::element_from_python;
    using impactx::python::python_owner;
    using impactx::python::try_share;

    /** The Python object of a lattice */
    using Self = nb::handle_t<Lattice>;

    /** Share the elements of several Python objects, @see element_from_python */
    Lattice::storage_type handles_from_python (nb::iterable const & objects)
    {
        Lattice::storage_type handles;
        for (nb::handle const obj : objects) { handles.push_back(element_from_python(obj)); }
        return handles;
    }

    /** Keep the simulation alive for as long as the returned object lives
     *
     * A lattice reached through ``sim.lattice`` is a member of that simulation, and the
     * view refers to it without keeping the simulation alive -- a strong link there would
     * make a reference cycle and defer the simulation's destruction past AMReX shutdown. So
     * the view can outlive its simulation, and then says so.
     *
     * An operation that runs Python -- a user callback, or a finalizer of an element it
     * releases -- can drop the last reference to the simulation while it is still walking its
     * lattice. The simulation would then be destroyed mid-operation, and its destructor
     * finalizes, which refuses while a traversal is in progress: an exception out of a
     * destructor ends the process.
     *
     * Holding a strong reference for the duration makes that impossible; the simulation
     * is destroyed after the call returns, as the caller intended.
     *
     * @param self the Python lattice object
     * @return a reference to the owning simulation, or None for a standalone lattice
     */
    [[nodiscard]] nb::object retain_parent (Self self)
    {
        if (!nb::hasattr(self, "_parent_sim")) { return nb::none(); }  // a standalone lattice

        nb::object parent = self.attr("_parent_sim")();
        if (parent.is_none())
        {
            throw std::runtime_error(
                "This lattice belonged to a simulation that no longer exists. Keep a "
                "reference to the simulation for as long as you use its lattice.");
        }
        return parent;
    }

    /** The C++ lattice behind a bound lattice object
     *
     * Hold the result of @see retain_parent while using it.
     */
    Lattice & lattice_of (Self self) { return *nb::inst_ptr<Lattice>(self); }

    /** The Python object of the element at a lattice position
     *
     * An element that was not created in Python gets its Python object on first access. The
     * lattice keeps it from then on, so that repeated access returns the same object.
     */
    nb::object element_at (Lattice & lattice, Lattice::size_type i)
    {
        nb::handle const owner = python_owner(lattice[i]);
        if (owner.is_valid()) { return nb::borrow(owner); }

        nb::object const element = nb::cast(lattice[i]);
        // The same element, now with its Python object: not an edit of the sequence. The
        // tracking loop can read this handle from another thread, so leave it alone then.
        if (!lattice.is_being_traversed()) { lattice[i] = element_from_python(element); }
        return element;
    }

    /** Show Python's cyclic garbage collector what a lattice object keeps alive
     *
     * An element can refer back to the lattice or its simulation through a Python attribute.
     * The collector finds such a cycle only if it knows that the lattice holds the element.
     *
     * It must see each reference exactly once. A handle that is shared with someone else, such
     * as the tracking state of a running simulation, is therefore left out, which keeps the
     * element alive.
     */
    int traverse_lattice (PyObject * self, visitproc visit, void * arg)
    {
        if (int const stop = impactx::python::visit_attributes<Lattice>(self, visit, arg)) { return stop; }

        // also called for objects that are not constructed yet
        if (!nb::inst_ready(self)) { return 0; }
        for (auto const & handle : *nb::inst_ptr<Lattice>(self))
        {
            bool const is_unique = std::visit(
                [](auto const & el) { return el.use_count() == 1; }, handle);
            if (is_unique) { Py_VISIT(python_owner(handle).ptr()); }
        }
        return 0;
    }

    /** Break the reference cycles of an unreachable lattice object
     *
     * This leaves the elements in place, because a simulation still has to finalize them. A
     * cycle through an element also runs through its attributes, where Python can break it.
     */
    int clear_lattice (PyObject * self)
    {
        impactx::python::clear_attributes<Lattice>(self);
        return 0;
    }

    PyType_Slot lattice_slots[] = {
        {Py_tp_init, reinterpret_cast<void *>(impactx::python::init_placeholder)},
        {Py_tp_traverse, reinterpret_cast<void *>(traverse_lattice)},
        {Py_tp_clear, reinterpret_cast<void *>(clear_lattice)},
        {0, nullptr}
    };
}


/** Resolve a slice against the lattice, the way a list does
 *
 * The bounds of a slice can be arbitrary objects with an @c __index__ of their own,
 * and running one is Python: it can reach this very lattice and clear or resize it.
 * Reading the length first and normalizing against it would leave bounds describing a
 * lattice that no longer exists, and the callers index without checking.
 *
 * So do it in the order @c list does: unpack the slice, which is what runs
 * @c __index__, and only then adjust against the length the lattice has by that point.
 *
 * @param slice the slice to resolve
 * @param v the lattice it indexes
 * @param[out] start first position
 * @param[out] stop one past the last position
 * @param[out] step distance between positions
 * @param[out] length how many positions the slice names
 */
inline void resolve_slice (
    nb::slice const & slice,
    impactx::Lattice const & v,
    size_t & start,
    size_t & stop,
    size_t & step,
    size_t & length
    )
    {
    Py_ssize_t start_i = 0, stop_i = 0, step_i = 0;
    if (PySlice_Unpack(slice.ptr(), &start_i, &stop_i, &step_i) < 0)
    {
        throw nb::python_error();
    }

    // __index__ has run by now and may have changed the lattice
    Py_ssize_t const length_i = PySlice_AdjustIndices(
        static_cast<Py_ssize_t>(v.size()), &start_i, &stop_i, step_i);

    start = static_cast<size_t>(start_i);
    stop = static_cast<size_t>(stop_i);
    step = static_cast<size_t>(step_i);
    length = static_cast<size_t>(length_i);
    }

void init_lattice(nb::module_& me)
{
    namespace ix_diag = ::impactx::diagnostics;

    // The lattice holds the element objects it is given, as a Python list holds its items:
    // one object may sit at several positions, and changing it changes what is tracked.
    using KnownElementsList = Lattice;

    nb::class_<KnownElementsList> kel(
        me, "KnownElementsList",
        nb::dynamic_attr(), nb::is_weak_referenceable(), nb::type_slots(lattice_slots)
    );
    impactx::python::register_attributes(kel);

    /** The element a Python object refers to, as an identity key
     *
     * ``nullptr`` when the object is not a lattice element at all, so that asking whether
     * a string is in the lattice answers no rather than raising.
     */
    auto const element_address = [](nb::handle obj) -> void const * {
        elements::ElementHandle handle;
        return try_share(obj, handle) ? elements::address(handle) : nullptr;
    };

    /** Normalize and bounds-check a Python index, allowing negative indexing */
    auto const checked_index = [](KnownElementsList const & v, Py_ssize_t index) -> KnownElementsList::size_type {
        auto const n = static_cast<Py_ssize_t>(v.size());
        if (index < 0) { index += n; }
        if (index < 0 || index >= n) { throw nb::index_error("Index out of range"); }
        return static_cast<KnownElementsList::size_type>(index);
    };

    kel
        .def(nb::init<>())

        .def("append",
             [](Self self, nb::object const & el) {
                 auto const parent = retain_parent(self);  // outlives this call
                 lattice_of(self).push_back(element_from_python(el));
             },
             nb::arg("element"),
             "Add an element to the end of the lattice.\n\n"
             "The lattice holds this element, so changing it afterwards changes what is\n"
             "tracked. Adding the same element twice places it at two positions. For two\n"
             "independent elements, add ``element.copy()`` or construct a second one."
        )

        .def("extend",
             [](Self self, nb::iterable const & l) {
                 auto const parent = retain_parent(self);  // outlives this call

                 // convert everything first, so a bad entry leaves the lattice unchanged
                 auto pending = handles_from_python(l);
                 for (auto & handle : pending) { lattice_of(self).push_back(std::move(handle)); }
                 return self;
             },
             nb::arg("elements"),
             "Add several elements to the lattice."
        )

        .def_prop_ro("generation",
             [](Self self) { auto const parent = retain_parent(self); return lattice_of(self).generation(); },
             "How often the sequence of elements changed.\n\n"
             "Counts structural edits only: changing a parameter on an element that is\n"
             "already in the lattice does not move anything and does not change this.\n"
             "A view that remembers positions compares this to notice they went stale.\n\n"
             "Compare it for equality, not by how far it moved: one call can edit the\n"
             "sequence in several steps, as deleting a selection does."
        )

        .def("size", [](Self self) { auto const parent = retain_parent(self); return lattice_of(self).size(); })
        .def("is_empty", [](Self self) { auto const parent = retain_parent(self); return lattice_of(self).empty(); })
        .def("__len__", [](Self self) { auto const parent = retain_parent(self); return lattice_of(self).size(); },
             "The length of the list.")

        .def("clear",
             [](Self self) {
                 auto const parent = retain_parent(self);  // outlives this call
                 lattice_of(self).clear();
             },
             "Remove all elements from the lattice."
        )

        .def("pop_back",
             [](Self self) -> nb::typed<nb::object, nb::any> {
                 auto const parent = retain_parent(self);  // outlives this call
                 auto & v = lattice_of(self);
                 if (v.empty()) { throw nb::index_error("pop from empty lattice"); }
                 nb::object last = element_at(v, v.size() - 1);
                 v.pop_back();
                 return last;
             },
             "Remove and return the last element of the lattice."
        )

        .def("__iter__",
             [](Self self) {
                 auto const parent = retain_parent(self);  // outlives this call
                 auto & v = lattice_of(self);
                 nb::list out;
                 for (KnownElementsList::size_type i = 0; i < v.size(); ++i) { out.append(element_at(v, i)); }
                 return nb::iter(out);
             },
             "Iterate over the elements of the lattice."
        )

        .def("__getitem__",
             [checked_index](Self self, Py_ssize_t index) -> nb::typed<nb::object, nb::any> {
                 auto const parent = retain_parent(self);  // outlives this call
                 auto & v = lattice_of(self);
                 return element_at(v, checked_index(v, index));
             },
             nb::arg("index"),
             "Return the element at a position."
        )

        .def("__setitem__",
             [checked_index](Self self, Py_ssize_t index, nb::object const & el) {
                 auto const parent = retain_parent(self);  // outlives this call
                 auto & v = lattice_of(self);
                 auto const i = checked_index(v, index);
                 v.replace(i, element_from_python(el));
             },
             nb::arg("index"), nb::arg("element"),
             "Replace the element at a position."
        )

        .def("__getitem__",
             [](Self self, nb::slice const & slice) {
                 auto const parent = retain_parent(self);  // outlives this call
                 auto & v = lattice_of(self);
                 size_t start = 0, stop = 0, step = 0, length = 0;
                 resolve_slice(slice, v, start, stop, step, length);

                 // A slice is a new lattice over the same elements, like a Python list
                 // slice. It is a plain lattice even when sliced from a subclass, as
                 // slicing a `list` subclass gives a plain `list`.
                 KnownElementsList sliced;
                 for (size_t i = 0; i < length; ++i)
                 {
                     sliced.push_back(copy_handle(v[start + i * step]));
                 }
                 return sliced;
             },
             nb::arg("slice"),
             "Return a new lattice holding the selected elements."
        )

        .def("__setitem__",
             [](Self self, nb::slice const & slice, nb::iterable const & value) {
                 auto const parent = retain_parent(self);  // outlives this call
                 auto & v = lattice_of(self);

                 // Convert first, for two reasons: a bad entry must leave the lattice
                 // untouched, and consuming the iterable can itself change the lattice --
                 // a generator is free to append to it. Positions computed before that
                 // would name the wrong elements, so the bounds are taken afterwards,
                 // against the length the lattice actually has. This is also the order
                 // list.__setitem__ uses.
                 auto pending = handles_from_python(value);

                 size_t start = 0, stop = 0, step = 0, length = 0;
                 resolve_slice(slice, v, start, stop, step, length);

                 if (step != 1 && pending.size() != length)
                 {
                     std::string const msg =
                         "attempt to assign sequence of size " + std::to_string(pending.size()) +
                         " to extended slice of size " + std::to_string(length);
                     throw nb::value_error(msg.c_str());
                 }

                 // replacing nothing with nothing changes nothing
                 if (length == 0 && pending.empty()) { return; }

                 // Build the result and then replace the lattice in one step. This takes linear
                 // time, and a finalizer of a displaced element finds the final lattice.
                 Lattice::storage_type next;
                 if (step == 1)
                 {
                     // a contiguous slice may change the length: head, the new elements, tail
                     auto const at = [&v](size_t i) { return v.begin() + static_cast<std::ptrdiff_t>(i); };
                     next.reserve(v.size() - length + pending.size());
                     next.insert(next.end(), v.begin(), at(start));
                     next.insert(next.end(), pending.begin(), pending.end());
                     next.insert(next.end(), at(start + length), v.end());
                     pending.clear();
                 }
                 else
                 {
                     next.assign(v.begin(), v.end());
                     for (size_t i = 0; i < length; ++i)
                     {
                         next[start + i * step] = std::move(pending[i]);
                     }
                 }
                 v.assign(std::move(next));
             },
             nb::arg("slice"), nb::arg("elements"),
             "Replace the selected elements."
        )

        .def("__delitem__",
             [](Self self, nb::slice const & slice) {
                 auto const parent = retain_parent(self);  // outlives this call
                 auto & v = lattice_of(self);
                 size_t start = 0, stop = 0, step = 0, length = 0;
                 resolve_slice(slice, v, start, stop, step, length);
                 // Nothing selected changes nothing, and must not count as an edit:
                 // that would void every selection taken on this lattice.
                 if (length == 0) { return; }

                 // Mark what goes, then keep the rest in one pass. Removing positions one
                 // at a time moves the tail of the lattice on every removal, which is
                 // quadratic in the length of the lattice; a slice over a long beamline is
                 // exactly where that bites. `step` is unsigned, so a negative step counts
                 // down through wraparound -- marking sidesteps the question of which
                 // position is the largest.
                 std::vector<bool> dropped(v.size(), false);
                 for (size_t i = 0; i < length; ++i)
                 {
                     dropped[start + i * step] = true;
                 }

                 Lattice::storage_type kept;
                 kept.reserve(v.size() - length);
                 for (Lattice::size_type i = 0; i < v.size(); ++i)
                 {
                     if (!dropped[i]) { kept.push_back(v[i]); }
                 }
                 v.assign(std::move(kept));
             },
             nb::arg("slice"),
             "Remove the selected elements."
        )

        .def("__delitem__",
             [checked_index](Self self, Py_ssize_t index) {
                 auto const parent = retain_parent(self);  // outlives this call
                 auto & v = lattice_of(self);
                 v.erase(checked_index(v, index));
             },
             nb::arg("index"),
             "Remove the element at a position.\n\n"
             "An element that also sits at other positions keeps those."
        )

        .def("insert",
             [](Self self, Py_ssize_t index, nb::object const & el) {
                 auto const parent = retain_parent(self);  // outlives this call
                 auto & v = lattice_of(self);
                 auto handle = element_from_python(el);

                 // Python list semantics: an out-of-range index clamps rather than raises
                 auto const n = static_cast<Py_ssize_t>(v.size());
                 if (index < 0) { index += n; }
                 index = std::clamp<Py_ssize_t>(index, 0, n);

                 v.insert(static_cast<KnownElementsList::size_type>(index), std::move(handle));
             },
             nb::arg("index"), nb::arg("element"),
             "Insert an element before a position."
        )

        // By identity, deliberately, and by identity only. Elements compare by value, so
        // two distinct elements with the same parameters are equal; for locating an
        // occurrence in a lattice the caller means the element they hold, not another one
        // configured the same way. This is why ``element in lattice`` can be False while
        // ``lattice == [element]`` is True.
        .def("index",
             [element_address](Self self, nb::handle el) {
                 auto const parent = retain_parent(self);  // outlives this call
                 auto & v = lattice_of(self);
                 auto const * wanted = element_address(el);
                 for (KnownElementsList::size_type i = 0; i < v.size(); ++i)
                 {
                     if (wanted != nullptr && elements::address(v[i]) == wanted) { return i; }
                 }
                 throw nb::value_error("element is not in the lattice");
             },
             nb::arg("element"),
             "Return the first position holding this element."
        )

        .def("count",
             [element_address](Self self, nb::handle el) {
                 auto const parent = retain_parent(self);  // outlives this call
                 auto & v = lattice_of(self);
                 auto const * wanted = element_address(el);
                 KnownElementsList::size_type n = 0;
                 if (wanted == nullptr) { return n; }
                 for (KnownElementsList::size_type i = 0; i < v.size(); ++i)
                 {
                     if (elements::address(v[i]) == wanted) { ++n; }
                 }
                 return n;
             },
             nb::arg("element"),
             "Return how many positions this element occupies."
        )

        .def("__contains__",
             [element_address](Self self, nb::handle el) {
                 auto const parent = retain_parent(self);  // outlives this call
                 auto & v = lattice_of(self);
                 auto const * wanted = element_address(el);
                 if (wanted == nullptr) { return false; }
                 for (KnownElementsList::size_type i = 0; i < v.size(); ++i)
                 {
                     if (elements::address(v[i]) == wanted) { return true; }
                 }
                 return false;
             },
             nb::arg("element")
        )

        .def("remove",
             [element_address](Self self, nb::handle el) {
                 auto const parent = retain_parent(self);  // outlives this call
                 auto & v = lattice_of(self);
                 auto const * wanted = element_address(el);
                 if (wanted != nullptr)
                 {
                     for (KnownElementsList::size_type i = 0; i < v.size(); ++i)
                     {
                         if (elements::address(v[i]) != wanted) { continue; }
                         v.erase(i);
                         return;
                     }
                 }
                 throw nb::value_error("element is not in the lattice");
             },
             nb::arg("element"),
             "Remove the first occurrence of this element."
        )

        .def("__reversed__",
             [](Self self) {
                 auto const parent = retain_parent(self);  // outlives this call
                 auto & v = lattice_of(self);
                 nb::list out;
                 for (KnownElementsList::size_type i = v.size(); i-- > 0; ) { out.append(element_at(v, i)); }
                 return nb::iter(out);
             },
             "Iterate over the elements from the end."
        )

        .def(
            "transfer_map",
            // The reference particle is taken by value. nanobind copies it
            // from the caller on entry, so the caller's ``sim.beam.ref`` is
            // not modified when the internal traversal advances the
            // reference.
            [](
                Self self,
                RefPart ref,
                std::string order,
                bool fallback_identity_map
            )
            {
                auto const parent = retain_parent(self);  // outlives this call
                auto const & v = lattice_of(self);
                if (order != "linear") {
                    throw std::runtime_error(
                        "Only the calculation of linear transfer maps is "
                        "currently supported."
                    );
                }
                auto const on_missing = fallback_identity_map
                    ? ix_diag::OnMissingLinearMap::IdentitySilent
                    : ix_diag::OnMissingLinearMap::Throw;
                return ix_diag::linear_map(v, ref, on_missing);
            },
            nb::arg("ref"),
            nb::arg("order") = "linear",
            nb::arg("fallback_identity_map") = false,
            "Calculate the end-to-end transfer map of the elements in the list.\n\n"
            "Currently only the linear transfer map is implemented (``order=\"linear\"``);\n"
            "the ``order`` parameter is reserved for future higher-order extensions.\n"
            "In linear mode the 6x6 map is composed element by element, using each\n"
            "element's analytic per-slice linear transport map.\n\n"
            "Collective effects like space charge, Coherent/Incoherent Synchrotron\n"
            "Radiation (CSR/ISR), and wakefield effects are not applied here; the\n"
            "returned map describes the purely linear single-particle dynamics of the\n"
            "design lattice.\n\n"
            "Phase-space ordering in the returned matrix is (x, px, y, py, t, pt).\n\n"
            ":param ref: reference particle at the starting s\n"
            ":param order: So far, only the calculation of linear transfer maps is supported.\n"
            ":param fallback_identity_map: For elements with an undefined transfer map in the lattice, assume the identity matrix.\n"
        )

        .def(
            "map_trace",
            [](Self self, RefPart ref)  // intentional copy of ref
            {
                auto const parent = retain_parent(self);  // outlives this call
                auto const & v = lattice_of(self);
                auto const trace = ix_diag::map_trace(v, ref);

                nb::list out;
                for (auto const & e : trace)
                {
                    nb::dict d;
                    d["s"] = e.s;
                    d["name"] = e.element_name;
                    d["type"] = e.element_type;
                    d["M"] = e.M_cumulative;
                    out.append(std::move(d));
                }
                return out;
            },
            nb::arg("ref"),
            "Trace the cumulative 6x6 linear transport map element by element.\n\n"
            "The reference particle is passed by value (intentional copy); the\n"
            "caller's reference particle is not modified in place. This matches\n"
            "the convention used by ``transfer_map``.\n\n"
            "This per-element trace is what ``sim.twiss()`` consumes to transport\n"
            "Twiss functions through the lattice.\n\n"
            "If you only need the final cumulative map at the lattice exit,\n"
            "prefer ``transfer_map(ref)`` instead of indexing the last entry\n"
            "of ``map_trace(ref)``.\n\n"
            ":param ref: A reference particle.\n"
            ":return: A list of dictionaries, one per lattice element plus a\n"
            "    leading entry for the starting position. Each entry contains:\n\n"
            "    * ``s``    -- integrated path length along the reference orbit,\n"
            "      in meters;\n"
            "    * ``name`` -- user-supplied element name (empty string if not\n"
            "      named);\n"
            "    * ``type`` -- element type string (e.g. ``\"Drift\"``,\n"
            "      ``\"Quad\"``, ``\"Sbend\"``);\n"
            "    * ``M``    -- cumulative 6x6 linear transport map from the\n"
            "      start of the lattice to the exit of this element (a\n"
            "      ``Map6x6`` instance; call ``.to_numpy()`` for a standard\n"
            "      C-ordered NumPy array).\n\n"
            "    The first entry always has the identity map at the starting\n"
            "    ``s``; the last entry contains the same map as ``transfer_map``."
        )
    ;


    // lattice transformations
    nb::module_ met = me.def_submodule(
        "transformation",
        "Transform and modify lattices"
    );

    met.def(
        "insert_element_every_ds",
        [](Self source, amrex::ParticleReal ds, elements::ElementHandle const & element) {
            auto const parent = retain_parent(source);  // outlives this call
            auto const result = impactx::elements::transformation::insert_element_every_ds(
                lattice_of(source), ds,
                elements::visit([](auto const & el) { return elements::KnownElements(el); }, element)
            );

            // An element that came through unsplit is still the element the caller put in,
            // with its Python subclass and its attributes.
            KnownElementsList out;
            for (auto const & handle : result) { out.push_back(copy_handle(handle)); }
            return out;
        },
        nb::arg("list"),
        nb::arg("ds"),
        nb::arg("element"),
        "Insert an element every s into an element list.\n\n"
        "Returns a new lattice. Elements that are not split are the same objects as\n"
        "in the lattice given; an element that a split falls inside is replaced by two\n"
        "new elements covering its halves, which carry its parameters but not a Python\n"
        "subclass or attributes."
    );
}
