#!/usr/bin/env python3
"""Translate the C++ element pushers of ImpactX into SymPy forward maps.

The C++ pushers are the single source of the physics. This front end reads, with
libclang, every element ``<Name>GPU`` that declares ``adjoint_param_names`` (the
elements with a VJP) and evaluates its ``compute_constants`` and phase-space
``operator()`` symbolically. The result is the ``ElementMap`` the VJP generator
differentiates (generate_adjoints.py).

Rules of the translation:

* the differentiable parameters are the element's ``adjoint_param_names``; each
  names a member ``m_<name>``: a float, or an ``amrex::SmallMatrix`` (one parameter
  per entry, in row-major order, as many as the name's ``adjoint_param_sizes``)
* members that ``compute_constants`` computes from a parameter are inlined, so that
  derivatives reach the parameter; members computed from the reference particle
  only stay constants, bound to the C++ member (the generated kernels run on the
  prepared element, where these members are valid)
* reference-particle values (``refpart.pt``, ``refpart.beta()``, ...) and other
  members (e.g. ``m_unit``) are constants, bound to their C++ expression; so are
  the constants of ablastr (``pi``, ``c``, see forward_maps.NAMED_CONSTANTS), bound
  to their qualified name
* the accessors of the reference particle (``refpart.beta()``, ...) are also
  translated from their C++ in ReferenceParticle.H, in terms of its fields: with the
  definitions of the cached members, they give the dependence of the map on the
  reference energy ``refpart.pt`` (ElementMap.energy_definitions)
* the push of the reference particle, ``operator() (RefPart & refpart)``, is
  translated with the fields of ``refpart`` as its variables: the energy after it
  (ElementMap.reference_energy) gives the VJP of the push for the energy
* the supported C++: arithmetic, literals (``1_prt``, ``0.5``), ``powi<N>`` (N an
  integer literal, also negative), ``sqrt``, ``abs``, ``log``, trigonometric and
  hyperbolic functions, ``auto const [s, c] = amrex::Math::sincos(a)``, the function
  families of forward_maps.py (``quad_functions(z).C``, ...),
  ``amrex::SmallMatrix`` and ``SmallVector`` values (brace-list initialization,
  products, element access; a member of matrix type is one constant per entry),
  ``amrex::GpuComplex`` values (construction from two reals, arithmetic, ``sqrt``,
  ``log``, ``.m_real``, ``.m_imag``), calls of the element's own member functions
  and of the helper functions of ImpactX (``src/``), evaluated in place, with their
  ``return`` value (also a struct, returned as a brace list, e.g. ``return {a, b}``,
  and read by field) and their non-const reference arguments, and
  ``if (...) throw`` validity checks (skipped)
* branches (``if``/``else`` and ternaries) on uniform, non-differentiable conditions,
  e.g. an enum setting: the members of enum or bool type are settings with a finite
  set of values, and an element can declare the settings its VJP covers with
  ``bool adjoint_supported () const``, one ``return`` of a condition on them (its
  VJP is then translated for these settings only; validate_adjoint rejects the others
  at run time). A branch whose condition has the same value for all covered settings
  is the only one translated; otherwise each variable the branches set differently
  becomes a ``Piecewise``
* an element without ``compute_constants`` caches nothing
* anything else, in particular a branch on the particle state or on a parameter,
  becomes an error marker; it raises with the reason if an output of the map
  depends on it, so code the map does not use (e.g. spin constants) is ignored

Requires the ``libclang`` Python package (see requirements.txt) and the
``compile_commands.json`` of a configured scalar CPU build, i.e. without GPU or
AMReX SIMD (exported by CMake with ``ImpactX_ADJOINT``). libclang parses with the header search path of the build's
own C++ compiler.
"""

from __future__ import annotations

import itertools
import json
import os
import re
import shlex
import subprocess
from dataclasses import dataclass
from pathlib import Path

import clang.cindex as ci
import sympy as sp
from forward_maps import (
    FUNCTION_FAMILIES,
    NAMED_CONSTANTS,
    NSLICE,
    PHASE,
    REFERENCE_ENERGY,
    TAU,
    ZEVAL,
    ElementMap,
    Im,
    Integration,
    Re,
)

K = ci.CursorKind

PHASE_NAMES = ["x", "y", "t", "px", "py", "pt"]

# C++ math functions -> SymPy
_FUNCTIONS = {
    "sqrt": sp.sqrt,
    "abs": sp.Abs,
    "fabs": sp.Abs,
    "sin": sp.sin,
    "cos": sp.cos,
    "tan": sp.tan,
    "sinh": sp.sinh,
    "cosh": sp.cosh,
    "tanh": sp.tanh,
    "exp": sp.exp,
    "log": sp.log,
    "atan": sp.atan,
    "asin": sp.asin,
    "acos": sp.acos,
}

# statement-level calls without effect on the particle map: the compute_constants
# of the mixins (e.g. Alignment::compute_constants)
_IGNORED_CALLS = {"compute_constants"}

# the environment key of the return value of a function body
_RETURN = "$return"

# the C++ of the number of slices: nslice() returns an int, and the products of its
# powers in the generated expressions must not overflow
_NSLICE_CXX = "amrex::ParticleReal(nslice())"

# the integrators of Integrators.H that an element's operator() can push with: their
# orders (None: the order is an argument) and the element's maps they call
_INTEGRATORS = {
    "symp_integrate_particle": (None, ("map1", "map2")),
    "symp2_integrate_particle": ((2,), ("map1", "map2")),
    "symp4_integrate_particle": ((4,), ("map1", "map2")),
    "symp6_integrate_particle": ((6,), ("map1", "map2")),
}


class TranslationError(RuntimeError):
    pass


class UnsupportedBuild(TranslationError):
    """The compile commands are not those of a scalar CPU build."""


@dataclass(frozen=True)
class Unsupported:
    """A value the front end could not translate; raises when it is used."""

    reason: str


@dataclass(frozen=True)
class FamilyValue:
    """The result of a function-family helper call, e.g. quad_functions(z)."""

    family: object
    arg: sp.Expr

    def field(self, name: str) -> sp.Expr:
        for f, field in self.family.members.items():
            if field == name:
                return f(self.arg)
        raise TranslationError(f"{self.family.cxx}(...) has no field '{name}'")


@dataclass(frozen=True)
class StructValue:
    """A struct value, e.g. the result of a helper function: its fields by name."""

    fields: dict

    def field(self, name: str):
        if name not in self.fields:
            return Unsupported(
                f"no field '{name}' in a struct of {sorted(self.fields)}"
            )
        return self.fields[name]


@dataclass(frozen=True)
class BraceList:
    """The values of a returned brace list, e.g. ``return {a, b}``."""

    values: tuple


@dataclass(frozen=True)
class MatrixValue:
    """An ``amrex::SmallMatrix`` (or ``SmallVector``) value: its entries and the index
    of its first row and column (0 or 1, as the type's ``StartIndex``)."""

    matrix: sp.ImmutableMatrix
    start: int

    @property
    def shape(self) -> tuple[int, int]:
        return self.matrix.shape


# SmallMatrix<T, rows, columns[, Order[, StartIndex]]>, as libclang spells canonical
# types: without the template arguments that equal their defaults (Order::F, 0).
# SmallVector<T, N, S> is an alias of SmallMatrix<T, N, 1, Order::F, S>.
_SMALL_MATRIX = re.compile(
    r"\bSmallMatrix<[^<>,]+,\s*(\d+),\s*(\d+)"
    r"(?:,\s*(?:amrex::)?Order::[CF])?(?:,\s*(\d+))?\s*>"
)


def _matrix_type(type_spelling: str) -> tuple[int, int, int] | None:
    """(rows, columns, start index) of an amrex::SmallMatrix type, else None."""
    m = _SMALL_MATRIX.search(type_spelling)
    return (int(m[1]), int(m[2]), int(m[3] or 0)) if m else None


def _value(v):
    """A SymPy expression; raises for error markers and helper results."""
    if isinstance(v, Unsupported):
        raise TranslationError(v.reason)
    if isinstance(v, FamilyValue):
        raise TranslationError(f"{v.family.cxx}(...) used without a field")
    if isinstance(v, MatrixValue):
        raise TranslationError(f"a {v.shape[0]}x{v.shape[1]} matrix used as a scalar")
    if isinstance(v, (StructValue, BraceList)):
        raise TranslationError("a struct used as a scalar")
    return v


def _tokens(c) -> list[str]:
    return [t.spelling for t in c.get_tokens()]


def _text(c) -> str:
    return " ".join(_tokens(c))


def _source(c) -> str:
    """The source text of a cursor on one line: its tokens, separated by a space where
    the source separates them (also for a source that is not a file on disk)."""
    text, end = "", None
    for token in c.get_tokens():
        if end is not None and token.extent.start.offset != end:
            text += " "
        text += token.spelling
        end = token.extent.end.offset
    return text


def _children(c) -> list:
    return list(c.get_children())


def _number(text: str) -> sp.Expr:
    """A C++ literal (also with the _prt or _rt suffix) as an exact number."""
    for suffix in ("_prt", "_rt"):
        text = text.removesuffix(suffix)
    if "." in text or "e" in text.lower():
        text = text.rstrip("fFlL")
    try:
        return sp.Rational(text)
    except (TypeError, ValueError):
        raise TranslationError(f"cannot read the literal '{text}'") from None


def _initializer(d):
    """The initializer of a VAR_DECL, or None: its child after the declared name (the
    children before it spell the type, e.g. the template arguments 6, 1 of
    ``SmallVector<T_Real, 6, 1>``)."""
    after = [x for x in _children(d) if x.extent.start.offset > d.location.offset]
    return after[0] if len(after) == 1 else None


def _qualified_name(d) -> str:
    """The name of a declaration with its namespaces and classes, e.g.
    ``ablastr::constant::math::pi``."""
    parts = []
    while d is not None and d.kind != K.TRANSLATION_UNIT:
        parts.append(d.spelling)
        d = d.semantic_parent
    return "::".join(reversed(parts))


def _strip(c):
    """Skip implicit casts and parentheses."""
    while c.kind in (K.UNEXPOSED_EXPR, K.PAREN_EXPR) and len(_children(c)) == 1:
        c = _children(c)[0]
    return c


def _callee_name(c) -> str | None:
    """The name of the function a CALL_EXPR calls."""
    if c.spelling:
        return c.spelling
    ch = _children(c)
    if ch:
        for d in ch[0].walk_preorder():
            if d.kind == K.OVERLOADED_DECL_REF:
                return d.spelling
    return None


def _template_arguments(callee) -> list:
    """The non-type template arguments of a called function, as expression cursors,
    e.g. the ``-2`` (a unary minus of a literal) in ``powi<-2>(x)``."""
    ref = callee
    while ref.kind == K.UNEXPOSED_EXPR and len(_children(ref)) == 1:
        ref = _children(ref)[0]
    names = (K.NAMESPACE_REF, K.OVERLOADED_DECL_REF, K.TYPE_REF, K.TEMPLATE_REF)
    return [x for x in _children(ref) if x.kind not in names]


_ARITHMETIC_OPERATORS = {"operator+", "operator-", "operator*", "operator/"}


def _overloaded_operator(c):
    """For an operator call, in a template or resolved to an arithmetic operator of a
    class (e.g. of amrex::SmallMatrix): (operator, operand cursors), else None."""
    operator, operands = None, []
    for x in _children(c):
        names = [
            d.spelling
            for d in x.walk_preorder()
            if d.kind == K.OVERLOADED_DECL_REF and d.spelling.startswith("operator")
        ]
        resolved = _strip(x)
        if x.kind == K.DECL_REF_EXPR and names and operator is None:
            operator = names[0].removeprefix("operator")
        elif (
            operator is None
            and c.spelling in _ARITHMETIC_OPERATORS
            and resolved.kind == K.DECL_REF_EXPR
            and resolved.spelling == c.spelling
        ):
            operator = c.spelling.removeprefix("operator")
        else:
            operands.append(x)
    return (operator, operands) if operator is not None else None


def _binary_opcode(c) -> str:
    """The operator of a BINARY_OPERATOR or compound assignment cursor."""
    lhs = _children(c)[0]
    return _tokens(c)[len(list(lhs.get_tokens()))]


def _is_complex_type(t) -> bool:
    """Is this an amrex::GpuComplex type, also through an alias (e.g. ``Complex``)?"""
    spellings = [t.spelling, t.get_canonical().spelling]
    decl = t.get_declaration()
    if decl.kind in (K.TYPE_ALIAS_DECL, K.TYPEDEF_DECL):
        spellings.append(decl.underlying_typedef_type.spelling)
    return any("GpuComplex" in s for s in spellings)


def _overloaded_decls(c) -> list:
    """The declarations an OVERLOADED_DECL_REF cursor names (e.g. the function
    templates of a call in a template; the Python bindings of libclang 18 register the
    C functions, but do not wrap them as Cursor methods)."""
    lib = ci.conf.lib
    return [
        lib.clang_getOverloadedDecl(c, i)
        for i in range(lib.clang_getNumOverloadedDecls(c))
    ]


def _is_condition(v) -> bool:
    """Is this a condition: a relation, a logic expression, true or false? (A SymPy
    Symbol is also a Boolean, but here it is a number.)"""
    return isinstance(
        v,
        (
            sp.core.relational.Relational,
            sp.logic.boolalg.BooleanFunction,
            sp.logic.boolalg.BooleanAtom,
        ),
    )


def _is_mutable_reference(t) -> bool:
    """Is this a reference to non-const, e.g. the type of an output parameter?"""
    return (
        t.kind == ci.TypeKind.LVALUEREFERENCE
        and not t.get_pointee().is_const_qualified()
    )


class ElementTranslator:
    """Translate one element struct (<Name>GPU) into an ElementMap."""

    def __init__(self, cls, name: str):
        self.cls = cls
        self.name = name
        #: the source tree (src/): helper functions defined in it are translated
        self.src = next(
            (
                d
                for d in Path(cls.location.file.name).resolve().parents
                if (d / "elements" / "All.H").is_file()
            ),
            None,
        )
        fields = [m for m in cls.walk_preorder() if m.kind == K.FIELD_DECL]
        self.members = {m.spelling for m in fields}
        self.member_types = {
            m.spelling: m.type.get_canonical().spelling for m in fields
        }
        self.methods = [
            m
            for m in cls.get_children()
            if m.kind in (K.CXX_METHOD, K.FUNCTION_TEMPLATE)
        ]
        #: settings: members of enum or bool type -> their values; and the names of the
        #: values of each enum member, e.g. {"m_model": {"linear_slac75": 0, ...}}
        self.domains: dict[str, list[int]] = {}
        self.enum_names: dict[str, dict[str, int]] = {}
        for m in fields:
            ctype = m.type.get_canonical()
            decl = ctype.get_declaration()
            if decl.kind == K.ENUM_DECL:
                names = {
                    c.spelling: c.enum_value
                    for c in decl.get_children()
                    if c.kind == K.ENUM_CONSTANT_DECL
                }
                self.enum_names[m.spelling] = names
                self.domains[m.spelling] = sorted(set(names.values()))
            elif ctype.kind == ci.TypeKind.BOOL:
                self.domains[m.spelling] = [0, 1]
        self.param_names = adjoint_param_names(cls)
        if not self.param_names:
            raise TranslationError(f"{name}: no adjoint_param_names")
        sizes = adjoint_param_sizes(cls) or [1] * len(self.param_names)
        if len(sizes) != len(self.param_names):
            raise TranslationError(f"{name}: adjoint_param_sizes and _names differ")
        #: name -> its symbol, or a MatrixValue of symbols for a matrix member
        self.params: dict[str, object] = {}
        #: the gradient slots, in order: (slot name, symbol, C++ expression)
        self.param_slots: list[tuple[str, sp.Symbol, str]] = []
        for n, size in zip(self.param_names, sizes):
            member = f"m_{n}"
            if n != "ds" and member not in self.members:  # m_ds is in mixin::Thick
                raise TranslationError(f"{name}: no member m_{n} for parameter '{n}'")
            shape = _matrix_type(self.member_types.get(member, ""))
            if shape is None:
                if size != 1:
                    raise TranslationError(f"{name}: {member} is a float, size {size}")
                self.params[n] = sp.Symbol(n, real=True)
                self.param_slots.append((n, self.params[n], member))
                continue
            rows, cols, start = shape
            if rows * cols != size:
                raise TranslationError(
                    f"{name}: {member} has {rows * cols} entries, size {size}"
                )
            entries = []
            for i in range(start, start + rows):
                row = []
                for j in range(start, start + cols):
                    index = f"{i}" if cols == 1 else f"{j}" if rows == 1 else f"{i},{j}"
                    sym = sp.Symbol(f"{n}_{index.replace(',', '_')}", real=True)
                    self.param_slots.append(
                        (f"{n}({index})", sym, f"{member}({index})")
                    )
                    row.append(sym)
                entries.append(row)
            self.params[n] = MatrixValue(sp.ImmutableMatrix(entries), start)
        self.param_symbols = {sym for _, sym, _ in self.param_slots}
        self.bindings: dict[sp.Symbol, str] = {}  # constant symbol -> C++ expression
        self.definitions: dict[sp.Symbol, sp.Expr] = {}  # bound member -> definition
        #: reference-particle accessor (e.g. refpart_beta) -> its definition in terms of
        #: the fields of the reference particle, or Unsupported
        self.reference_definitions: dict[sp.Symbol, object] = {}
        self.cached: dict[str, object] = {}  # members set in compute_constants
        self.enum_values: dict[sp.Symbol, int] = {}  # enum constant -> its value
        self.discrete: dict[sp.Symbol, list[int]] = {}  # setting -> its values
        self._depth = 0  # of member function calls evaluated in place
        self._in_reference_push = False  # translating operator() (RefPart &)?
        self._integrated = None  # the integrator call of operator(), while translated
        self._path = []  # the conditions on settings of the enclosing branches
        self.supported = sp.true  # the settings the VJP covers
        self.supported = self._translate_supported()
        self._translate_compute_constants()

    # -- reading the element ------------------------------------------------

    def _method(self, spelling: str, nparams: int, *, optional: bool = False):
        """(parameters, body) of the method; None if optional and not defined."""
        found = []
        for m in self.methods:
            body = [c for c in m.get_children() if c.kind == K.COMPOUND_STMT]
            params = [c for c in m.get_children() if c.kind == K.PARM_DECL]
            if m.spelling == spelling and body and len(params) == nparams:
                found.append((params, body[0]))
        if optional and not found:
            return None
        if len(found) != 1:
            raise TranslationError(
                f"{self.name}: expected one {spelling} with {nparams} parameters, "
                f"found {len(found)}"
            )
        return found[0]

    # -- symbols ------------------------------------------------------------

    def _const(self, cxx: str, hint: str) -> sp.Symbol:
        """The constant symbol bound to the C++ expression cxx."""
        for sym, text in self.bindings.items():
            if text == cxx:
                return sym
        sym = sp.Symbol(hint, real=True)
        while sym in self.bindings or sym in self.param_symbols:
            sym = sp.Symbol(sym.name + "_", real=True)
        self.bindings[sym] = cxx
        return sym

    def _member(self, member: str):
        """The value of a member m_* after compute_constants."""
        if member == "m_ds" and "ds" in self.params:
            return self.params["ds"]
        param = member.removeprefix("m_")
        if param in self.params:
            return self.params[param]
        if member in self.cached:
            if self._in_reference_push:
                return Unsupported(
                    f"{self.name}: the reference push reads {member}, which "
                    "compute_constants computes"
                )
            return self.cached[member]
        if member in self.domains:  # a setting, e.g. an enum: a constant
            sym = self._const(member, member)
            self.discrete[sym] = self.domains[member]
            return sym
        spelling = self.member_types.get(member, "")
        shape = _matrix_type(spelling)
        if shape is not None:
            return self._matrix_member(member, *shape)
        if "SmallMatrix" in spelling:
            return Unsupported(f"{self.name}: cannot read the matrix type {spelling}")
        if member in self.members or member == "m_ds":
            return self._const(member, member)
        return Unsupported(f"{self.name}: unknown member {member}")

    def _matrix_member(self, member: str, rows: int, cols: int, start: int):
        """A member of matrix type: one constant per entry, bound to its element access
        (e.g. ``m_R(1,2)``)."""

        def entry(i, j):
            if cols == 1:
                return self._const(f"{member}({i})", f"{member}_{i}")
            if rows == 1:
                return self._const(f"{member}({j})", f"{member}_{j}")
            return self._const(f"{member}({i},{j})", f"{member}_{i}_{j}")

        entries = [
            [entry(i, j) for j in range(start, start + cols)]
            for i in range(start, start + rows)
        ]
        return MatrixValue(sp.ImmutableMatrix(entries), start)

    def _enum_constant(self, ref) -> sp.Symbol:
        """An enum constant: a constant bound to its qualified C++ name (e.g.
        ``Model::linear_slac75``), defined as its value."""
        parent = ref.semantic_parent.spelling
        sym = self._const(f"{parent}::{ref.spelling}", f"{parent}_{ref.spelling}")
        self.enum_values[sym] = ref.enum_value
        self.definitions[sym] = sp.Integer(ref.enum_value)
        return sym

    @staticmethod
    def _condition(v):
        """A translated value as a condition: as in C++, a number (also a bool
        setting) is true if not 0."""
        v = _value(v)
        if _is_condition(v):
            return v
        return sp.Ne(v, 0, evaluate=False)

    def _cases(self, settings, supported=None):
        """The values {setting: value} of the given settings, and of those that
        adjoint_supported() and the enclosing branches read, for which
        adjoint_supported() and the conditions of the enclosing branches hold."""
        supported = self.supported if supported is None else supported
        condition = sp.And(supported, *self._path)
        settings = sorted(
            set(settings) | (condition.free_symbols & set(self.discrete)), key=str
        )
        enums = {s: sp.Integer(v) for s, v in self.enum_values.items()}
        for values in itertools.product(*(self.discrete[s] for s in settings)):
            case = dict(zip(settings, map(sp.Integer, values)))
            if condition.xreplace({**enums, **case}) == sp.true:
                yield case

    def _decide(self, cond):
        """The value of a uniform condition if it has this value for every setting the
        VJP covers (adjoint_supported): True or False; else (it differs, or it depends
        on other constants) None."""
        cond = self._condition(cond)
        if cond == sp.true or cond == sp.false:
            return cond == sp.true
        symbols = cond.free_symbols
        if not symbols <= set(self.discrete) | set(self.enum_values):
            return None
        enums = {s: sp.Integer(v) for s, v in self.enum_values.items()}
        outcomes = {
            cond.xreplace({**enums, **case}) == sp.true
            for case in self._cases(symbols & set(self.discrete))
        }
        # none: code that no covered setting reaches; translated as written
        return outcomes.pop() if len(outcomes) == 1 else None

    def _on_path(self, cond, holds: bool):
        """The condition of a branch (or its negation) on settings, to push on the
        path of the enclosing branches; true for other conditions."""
        if cond is None:
            return sp.true
        cond = self._condition(cond)
        if not cond.free_symbols <= set(self.discrete) | set(self.enum_values):
            return sp.true
        return cond if holds else sp.Not(cond)

    def _translate_supported(self):
        """The condition of the element's adjoint_supported() (true without one): the
        settings its VJP covers."""
        found = self._method("adjoint_supported", 0, optional=True)
        if found is None:
            return sp.true
        _, body = found
        statements = _children(body)
        if len(statements) != 1 or statements[0].kind != K.RETURN_STMT:
            raise TranslationError(
                f"{self.name}: adjoint_supported() must be one return statement"
            )
        cond = self.expr(_children(statements[0])[0], {})
        if isinstance(cond, Unsupported):
            raise TranslationError(cond.reason)
        cond = self._condition(cond)
        if not cond.free_symbols <= set(self.discrete) | set(self.enum_values):
            raise TranslationError(
                f"{self.name}: adjoint_supported() may read only enum and bool members"
            )
        if next(self._cases(set(), cond), None) is None:
            raise TranslationError(f"{self.name}: adjoint_supported() is never true")
        return cond

    def _define_reference_accessor(self, c, sym):
        """Define the constant sym of a call c of an accessor of the reference particle,
        e.g. refpart.beta(), by the C++ of the accessor: an expression of the fields of
        the reference particle (refpart.pt, ...), or Unsupported."""
        if sym in self.reference_definitions:
            return
        ref = c.referenced
        method = ref.get_definition() if ref is not None else None
        children = method.get_children() if method is not None else []
        body = [x for x in children if x.kind == K.COMPOUND_STMT]
        if method is None or not body or _children(c)[1:]:
            self.reference_definitions[sym] = Unsupported(
                f"{self.name}: cannot translate the accessor {_text(c)}"
            )
            return
        record = method.semantic_parent
        fields = [x.spelling for x in record.get_children() if x.kind == K.FIELD_DECL]
        # the accessor reads the fields of the reference particle (implicit this->)
        local = {f: self._const(f"refpart.{f}", f"refpart_{f}") for f in fields}
        self._depth += 1
        try:
            self._run(body[0], local, set())
        finally:
            self._depth -= 1
        value = local.get(_RETURN)
        if not isinstance(value, sp.Expr) or (value.free_symbols & set(PHASE)):
            value = Unsupported(f"{self.name}: no value of the accessor {_text(c)}")
        self.reference_definitions[sym] = value

    def energy_definitions(self, symbols) -> dict:
        """The constants among symbols that depend on the reference energy refpart.pt,
        through the definitions of the cached members and of the reference-particle
        accessors: {constant: its definition in terms of refpart.pt and of constants
        that do not depend on it}."""
        definitions = {**self.definitions, **self.reference_definitions}
        closed = {}

        def close(sym):
            """The definition of sym in terms of refpart.pt and of constants that do
            not depend on it; None if sym does not depend on refpart.pt."""
            if sym in closed:
                return closed[sym]
            closed[sym] = None  # a definition never reads itself
            d = definitions.get(sym)
            if isinstance(d, Unsupported):
                raise TranslationError(
                    f"{d.reason}: needed for the derivative by the reference energy"
                )
            if d is not None:
                subs = {s: close(s) for s in d.free_symbols}
                d = d.xreplace({s: v for s, v in subs.items() if v is not None})
                if REFERENCE_ENERGY in d.free_symbols:
                    closed[sym] = d
            return closed[sym]

        return {s: close(s) for s in symbols if close(s) is not None}

    def _energy_bindings(self, energy_definitions, reference_energy) -> dict[str, str]:
        """The C++ bindings of the constants the energy definitions and the reference
        energy after the reference push read."""
        exprs = [*energy_definitions.values()]
        if reference_energy is not None:
            exprs.append(reference_energy)
        read = set().union(*(d.free_symbols for d in exprs))
        return {s.name: self.bindings[s] for s in read if s in self.bindings}

    def _depends_on_params(self, v) -> bool:
        return bool(v.free_symbols & self.param_symbols)

    def _bind_reference_only(self, member: str, v):
        """A member computed from the reference particle only stays a constant,
        bound to the member; its definition is kept (see forward(inline=True))."""
        if (
            member in self.members
            and isinstance(v, sp.Basic)
            and not v.is_Atom
            and not self._depends_on_params(v)
            and not (v.free_symbols & set(PHASE))
        ):
            sym = self._const(member, member)
            self.definitions[sym] = v
            return sym
        return v

    # -- expressions --------------------------------------------------------

    def expr(self, c, env):
        c = _strip(c)
        k = c.kind
        if k in (K.INTEGER_LITERAL, K.FLOATING_LITERAL):
            return _number(_tokens(c)[0])
        if k == K.DECL_REF_EXPR:
            ref = c.referenced
            if ref is not None and ref.kind == K.ENUM_CONSTANT_DECL:
                return self._enum_constant(ref)
            if ref is not None and ref.kind == K.VAR_DECL:
                qualified = _qualified_name(ref)
                if qualified in NAMED_CONSTANTS:
                    return self._const(qualified, NAMED_CONSTANTS[qualified][0])
            if c.spelling in env:
                return env[c.spelling]
            return Unsupported(f"{self.name}: unknown name '{_text(c)}'")
        if k == K.CXX_BOOL_LITERAL_EXPR:
            return sp.true if _tokens(c)[0] == "true" else sp.false
        if k == K.MEMBER_REF_EXPR:
            return self._member_expr(c, env)
        if k == K.UNARY_OPERATOR:
            return self._unary(_tokens(c)[0], self.expr(_children(c)[0], env))
        if k == K.BINARY_OPERATOR:
            lhs, rhs = _children(c)
            return self._binary(
                _binary_opcode(c), self.expr(lhs, env), self.expr(rhs, env), c
            )
        if k == K.CONDITIONAL_OPERATOR:
            return self._ternary(*_children(c), env)
        if k == K.CALL_EXPR:
            return self._call(c, env)
        if k in (K.CXX_FUNCTIONAL_CAST_EXPR, K.CSTYLE_CAST_EXPR):
            return self.expr(_children(c)[-1], env)
        return Unsupported(f"{self.name}: unsupported expression {k.name}: {_text(c)}")

    def _unary(self, op, v):
        if isinstance(v, Unsupported):
            return v
        if isinstance(v, MatrixValue):
            return Unsupported(f"{self.name}: unsupported matrix operation {op}")
        if op == "-":
            return -_value(v)
        if op == "+":
            return _value(v)
        if op == "!":
            return sp.Not(self._condition(v))
        return Unsupported(f"{self.name}: unsupported unary operator '{op}'")

    def _binary(self, op, a, b, c=None):
        for v in (a, b):
            if isinstance(v, Unsupported):
                return v
        if isinstance(a, MatrixValue) or isinstance(b, MatrixValue):
            return self._matrix_binary(op, a, b, c)
        if op in ("&&", "||"):
            logic = sp.And if op == "&&" else sp.Or
            return logic(self._condition(a), self._condition(b))
        a, b = _value(a), _value(b)
        if op == "+":
            return a + b
        if op == "-":
            return a - b
        if op == "*":
            return a * b
        if op == "/":
            if a.is_Integer and b.is_Integer and c is not None:
                if not any("_prt" in t or "_rt" in t or "." in t for t in _tokens(c)):
                    return Unsupported(f"{self.name}: integer division {_text(c)}")
            return a / b
        relations = {
            "==": sp.Eq,
            "!=": sp.Ne,
            "<": sp.Lt,
            ">": sp.Gt,
            "<=": sp.Le,
            ">=": sp.Ge,
        }
        if op in relations:
            return relations[op](a, b, evaluate=False)
        return Unsupported(f"{self.name}: unsupported binary operator '{op}'")

    def _matrix_binary(self, op, a, b, c):
        """The product of two matrix values, the only matrix operation translated."""
        where = f"'{_text(c)}'" if c is not None else f"operator{op}"
        if op != "*" or not (isinstance(a, MatrixValue) and isinstance(b, MatrixValue)):
            return Unsupported(f"{self.name}: unsupported matrix operation {where}")
        if a.shape[1] != b.shape[0] or a.start != b.start:
            return Unsupported(
                f"{self.name}: matrix shapes or start indices do not match in {where}"
            )
        return MatrixValue(sp.ImmutableMatrix(a.matrix * b.matrix), a.start)

    def _index(self, m: MatrixValue, args, c, env):
        """The 0-based (row, column) of the entry m(i) of a vector or m(i, j) of a
        matrix value, or an Unsupported."""
        index = [self.expr(a, env) for a in args]
        rows, cols = m.shape
        if len(index) not in (1, 2) or not all(
            isinstance(i, sp.Integer) for i in index
        ):
            return Unsupported(f"{self.name}: cannot read the index of {_text(c)}")
        index = [int(i) - m.start for i in index]
        if len(index) == 2:
            i, j = index
        elif cols == 1:
            i, j = index[0], 0
        elif rows == 1:
            i, j = 0, index[0]
        else:
            return Unsupported(f"{self.name}: one index of a matrix in {_text(c)}")
        if not (0 <= i < rows and 0 <= j < cols):
            return Unsupported(f"{self.name}: index out of range in {_text(c)}")
        return i, j

    def _element(self, m: MatrixValue, args, c, env):
        """The entry m(i) of a vector or m(i, j) of a matrix value."""
        index = self._index(m, args, c, env)
        if isinstance(index, Unsupported):
            return index
        return m.matrix[index]

    @staticmethod
    def _index_arguments(c):
        """The index arguments of an entry access m(i) or m(i, j): a resolved call
        has the operator() reference after the object."""
        return [
            x
            for x in _children(c)[1:]
            if not (
                _strip(x).kind == K.DECL_REF_EXPR and _strip(x).spelling == "operator()"
            )
        ]

    def _assign_entry(self, st, op, lhs, rhs, env, assignable):
        """An assignment to an entry of a local matrix value, e.g. particle(1) = x."""
        obj = _strip(_children(lhs)[0]) if _children(lhs) else None
        name = obj.spelling if obj is not None else None
        if (
            obj is None
            or obj.kind != K.DECL_REF_EXPR
            or name not in assignable
            or name not in env
        ):
            raise TranslationError(
                f"{self.name}: unsupported assignment target: {_text(st)}"
            )
        m = env[name]
        if isinstance(m, Unsupported):
            return  # the reason the matrix could not be translated stays
        if not isinstance(m, MatrixValue):
            raise TranslationError(f"{self.name}: not a matrix value: {_text(st)}")
        index = self._index(m, self._index_arguments(lhs), lhs, env)
        value = self.expr(rhs, env)
        if not isinstance(index, Unsupported) and op != "=":
            value = self._binary(op[0], m.matrix[index], value)
        for v in (index, value):
            if isinstance(v, Unsupported):
                env[name] = v
                return
        if not isinstance(value, sp.Basic):
            env[name] = Unsupported(f"{self.name}: a non-scalar entry in {_text(st)}")
            return
        entries = sp.Matrix(m.matrix)
        entries[index] = value
        env[name] = MatrixValue(sp.ImmutableMatrix(entries), m.start)

    def _element_access(self, c, env):
        """m(i) or m(i, j) of a local or member matrix value m, else None."""
        ch = _children(c)
        if not ch:
            return None
        obj = _strip(ch[0])
        if obj.kind == K.DECL_REF_EXPR and c.spelling == obj.spelling:  # template
            m = env.get(obj.spelling)
        elif (
            obj.kind == K.MEMBER_REF_EXPR
            and not _children(obj)
            and c.spelling == "operator()"
        ):
            m = self._member_expr(obj, env)
        else:
            return None
        if isinstance(m, Unsupported):
            return m  # the reason the matrix could not be translated
        if not isinstance(m, MatrixValue):
            return None
        return self._element(m, self._index_arguments(c), c, env)

    def _init_list(self, init, shape, env):
        """A matrix value from a brace list: flat for a vector (missing entries are
        zero), nested rows for a matrix, as amrex::SmallMatrix's constructors."""
        rows, cols, start = shape
        items = _children(_strip(init))
        if rows == 1 or cols == 1:
            if any(_strip(x).kind == K.INIT_LIST_EXPR for x in items):
                return Unsupported(
                    f"{self.name}: nested braces of a vector: {_text(init)}"
                )
            values = [self.expr(x, env) for x in items]
            values += [sp.Integer(0)] * (rows * cols - len(values))
        elif not items:
            values = [sp.Integer(0)] * (rows * cols)
        else:
            nested = [_children(_strip(x)) for x in items]
            if len(nested) != rows or any(
                _strip(x).kind != K.INIT_LIST_EXPR or len(r) != cols
                for x, r in zip(items, nested)
            ):
                return Unsupported(f"{self.name}: cannot read the matrix {_text(init)}")
            values = [self.expr(x, env) for r in nested for x in r]
        if len(values) != rows * cols:
            return Unsupported(f"{self.name}: too many entries in {_text(init)}")
        for v in values:
            if isinstance(v, Unsupported):
                return v
            if not isinstance(v, sp.Basic):
                return Unsupported(f"{self.name}: a non-scalar entry in {_text(init)}")
        return MatrixValue(sp.ImmutableMatrix(rows, cols, values), start)

    def _ternary(self, cond, a, b, env):
        cv = self.expr(cond, env)
        reason = self._branch_reason(cv, cond)
        if reason is not None:
            return Unsupported(reason)
        decision = self._decide(cv)
        if decision is not None:  # the same branch for every covered setting
            return self.expr(a if decision else b, env)
        av = self._with_path(self._on_path(cv, True), lambda: self.expr(a, env))
        bv = self._with_path(self._on_path(cv, False), lambda: self.expr(b, env))
        return self._merge(cv, av, bv, cond)

    def _with_path(self, condition, evaluate):
        """evaluate() with the condition of a branch on the path."""
        self._path.append(condition)
        try:
            return evaluate()
        finally:
            self._path.pop()

    def _branch_reason(self, cv, cond):
        """Why a branch on this condition cannot be translated, or None."""
        if isinstance(cv, Unsupported):
            return cv.reason
        if isinstance(cv, (MatrixValue, FamilyValue)):
            return f"{self.name}: unsupported condition '{_text(cond)}'"
        varying = _value(cv).free_symbols & (set(PHASE) | self.param_symbols)
        if varying:
            return (
                f"{self.name}: branch on {sorted(map(str, varying))} in "
                f"'{_text(cond)}': write the map without this branch"
            )
        return None

    def _merge(self, cv, a, b, cond):
        """The value a if the condition holds, else b: a Piecewise."""
        for v in (a, b):
            if isinstance(v, Unsupported):
                return v
        if any(
            isinstance(v, (MatrixValue, FamilyValue, StructValue, BraceList))
            for v in (a, b)
        ):
            return Unsupported(
                f"{self.name}: a matrix or helper value in a branch on '{_text(cond)}'"
            )
        return sp.Piecewise((_value(a), self._condition(cv)), (_value(b), True))

    def _member_expr(self, c, env):
        ch = _children(c)
        field = c.spelling or _tokens(c)[-1]
        if not ch:  # implicit this->m_*: its current value in this body, if any
            v = env[field] if field in env else self._member(field)
            return self._bind_reference_only(field, v)
        base = _strip(ch[0])
        if base.kind == K.DECL_REF_EXPR and base.spelling == "refpart":
            key = f"refpart.{field}"
            if key in env:  # a field the reference push assigns
                return env[key]
            return self._const(key, f"refpart_{field}")
        if base.kind == K.DECL_REF_EXPR and base.spelling in env:
            v = env[base.spelling]
            if isinstance(v, FamilyValue):
                return v.field(field)
            if isinstance(v, Unsupported):
                return v
            if isinstance(v, sp.Expr) and field in ("m_real", "m_imag"):
                return Re(v) if field == "m_real" else Im(v)  # an amrex::GpuComplex
            if isinstance(v, StructValue):
                return v.field(field)
        return Unsupported(f"{self.name}: unsupported member access {_text(c)}")

    def _call(self, c, env):
        if c.spelling.startswith('operator""'):  # user-defined literal, e.g. 1_prt
            lits = [
                x
                for x in c.walk_preorder()
                if x.kind in (K.INTEGER_LITERAL, K.FLOATING_LITERAL)
            ]
            return _number(_tokens(lits[0])[0])
        ref = c.referenced
        if ref is not None and ref.kind == K.CONSTRUCTOR and len(_children(c)) == 1:
            # a copy of a matrix value, e.g. an argument passed by value
            v = self.expr(_children(c)[0], env)
            shape = _matrix_type(c.type.get_canonical().spelling)
            if isinstance(v, Unsupported):
                return v
            if isinstance(v, MatrixValue) and (*v.shape, v.start) == shape:
                return v
            return Unsupported(f"{self.name}: unsupported construction {_text(c)}")
        element = self._element_access(c, env)
        if element is not None:
            return element
        operator = _overloaded_operator(c)
        if operator is not None:  # an operator in a template, e.g. a - b, -a
            op, operands = operator
            vals = [self.expr(x, env) for x in operands]
            if len(vals) == 1:
                return self._unary(op, vals[0])
            if len(vals) == 2:
                return self._binary(op, vals[0], vals[1], c)
            return Unsupported(f"{self.name}: operator{op} with {len(vals)} operands")
        name = _callee_name(c)
        ch = _children(c)
        if ch and ch[0].kind == K.MEMBER_REF_EXPR:  # a method call
            base = _children(ch[0])
            if base and _strip(base[0]).spelling == "refpart":
                sym = self._const(f"refpart.{name}()", f"refpart_{name}")
                self._define_reference_accessor(c, sym)
                return sym
            if not base and name == "nslice":
                return NSLICE
            method = self._own_method(c)
            if method is not None:
                return self._inline(method, ch[1:], env, c)
            obj = _strip(base[0]) if base else None
            if (
                obj is not None
                and obj.kind == K.DECL_REF_EXPR
                and name in ("real", "imag")
            ):
                v = env.get(obj.spelling)
                if isinstance(v, Unsupported):
                    return v
                if isinstance(v, sp.Expr):  # an amrex::GpuComplex
                    return Re(v) if name == "real" else Im(v)
            return Unsupported(f"{self.name}: unsupported method call {_text(c)}")
        args = ch[1:]
        vals = [self.expr(a, env) for a in args]
        for v in vals:
            if isinstance(v, Unsupported):
                return v
        if any(isinstance(v, MatrixValue) for v in vals):
            return Unsupported(
                f"{self.name}: a matrix as a function argument: {_text(c)}"
            )
        if name == "powi":
            # the exponent is an integer constant expression, e.g. 2 or -2
            targs = _template_arguments(ch[0])
            exponent = self.expr(targs[0], {}) if len(targs) == 1 else None
            if len(vals) != 1 or not isinstance(exponent, sp.Integer):
                return Unsupported(
                    f"{self.name}: cannot read the exponent of {_text(c)}"
                )
            return _value(vals[0]) ** exponent
        if name in _FUNCTIONS:
            return _FUNCTIONS[name](*map(_value, vals))
        for family in FUNCTION_FAMILIES:
            if name == family.cxx and len(vals) == 1:
                return FamilyValue(family, _value(vals[0]))
        helper = self._helper_function(c, len(args))
        if helper is not None:
            return self._inline(helper, args, env, c, members=False)
        return Unsupported(f"{self.name}: unsupported call {_text(c)}")

    # -- statements ---------------------------------------------------------

    def _run(self, body, env, assignable):
        """Evaluate the statements of a function body in order, up to a return."""
        for st in body.get_children():
            self._statement(st, env, assignable)
            if _RETURN in env:
                return

    def _own_method(self, c):
        """(parameters, body) of the element's own member function that the call c
        calls on this object, else None."""
        ch = _children(c)
        if not ch or ch[0].kind != K.MEMBER_REF_EXPR:
            return None
        base = [_strip(x) for x in _children(ch[0])]
        if base and base[0].kind not in (K.OVERLOADED_DECL_REF, K.CXX_THIS_EXPR):
            return None  # a call on another object, e.g. refpart.beta()
        name, nargs = _callee_name(c), len(ch) - 1
        found = []
        for m in self.methods:
            body = [x for x in m.get_children() if x.kind == K.COMPOUND_STMT]
            params = [x for x in m.get_children() if x.kind == K.PARM_DECL]
            if m.spelling == name and body and len(params) == nargs:
                found.append((m, params, body[0]))
        return found[0] if len(found) == 1 else None

    def _helper_function(self, c, nargs):
        """(function, parameters, body) of the helper function of the source tree
        that the call c calls, else None, e.g. kinematic_terms(...) of
        elements/helper/Kinematics.H."""
        if self.src is None:
            return None
        candidates = []
        ref = c.referenced
        if ref is not None and ref.kind in (K.FUNCTION_DECL, K.FUNCTION_TEMPLATE):
            candidates.append(ref)
        for d in _children(c)[0].walk_preorder() if _children(c) else []:
            if d.kind == K.OVERLOADED_DECL_REF:
                candidates += _overloaded_decls(d)
        found = {}
        for f in candidates:
            f = f.get_definition() or f
            if f.kind not in (K.FUNCTION_DECL, K.FUNCTION_TEMPLATE):
                continue
            file = Path(f.location.file.name).resolve() if f.location.file else None
            body = [x for x in f.get_children() if x.kind == K.COMPOUND_STMT]
            params = [x for x in f.get_children() if x.kind == K.PARM_DECL]
            if file is None or self.src not in file.parents or not body:
                continue
            if len(params) == nargs:
                found[f.hash] = (f, params, body[0])
        return next(iter(found.values())) if len(found) == 1 else None

    def _struct(self, function, value, c):
        """The return value of a function: a returned brace list is the struct of its
        result type, its values the fields in their order of declaration."""
        if not isinstance(value, BraceList):
            return value
        decl = function.result_type.get_declaration()
        fields = [x.spelling for x in decl.get_children() if x.kind == K.FIELD_DECL]
        if len(fields) != len(value.values):
            return Unsupported(
                f"{self.name}: cannot match the returned braces to the fields of "
                f"{function.result_type.spelling} in {_text(c)}"
            )
        return StructValue(dict(zip(fields, value.values)))

    def _inline(self, function, args, env, c, members=True):
        """A call of the element's own member function or (members=False) of a helper
        function, evaluated in place: its return value; the arguments of non-const
        reference parameters take the values the function leaves in them."""
        function, params, body = function
        if self._depth >= 16:
            return Unsupported(f"{self.name}: function calls nest too deep")
        # a member function sees the members (with the values compute_constants gave
        # them so far) and its parameters, not the caller's locals; a helper function
        # sees its parameters only
        local = {k: v for k, v in env.items() if members and k in self.members}
        writes = {}
        for p, a in zip(params, args):
            local[p.spelling] = self.expr(a, env)
            if _is_mutable_reference(p.type):
                target = _strip(a)
                if target.kind != K.DECL_REF_EXPR or target.spelling not in env:
                    reason = f"{self.name}: unsupported output argument in {_text(c)}"
                    for name in writes.values():
                        env[name] = Unsupported(reason)
                    return Unsupported(reason)
                writes[p.spelling] = target.spelling
        self._depth += 1
        try:
            self._run(body, local, {p.spelling for p in params})
        finally:
            self._depth -= 1
        for param, target in writes.items():
            env[target] = local[param]
        if _RETURN not in local:
            return Unsupported(f"{self.name}: no value: {_text(c)}")
        return self._struct(function, local[_RETURN], c)

    def _branch(self, branch, env, assignable, condition=sp.true):
        """The values of the variables of env after a branch of an if statement (None:
        no else branch), taken where the condition holds; declarations in the branch
        stay local to it."""
        local = dict(env)
        if branch is not None:

            def run():
                if branch.kind == K.COMPOUND_STMT:
                    self._run(branch, local, set(assignable))
                else:
                    self._statement(branch, local, set(assignable))

            self._with_path(condition, run)
            if _RETURN in local:
                raise TranslationError(f"{self.name}: a return in an if statement")
        return {k: local[k] for k in env}

    def _if(self, st, env, assignable):
        """An if statement on a uniform condition, e.g. an enum setting."""
        ch = _children(st)
        if len(ch) not in (2, 3):
            raise TranslationError(
                f"{self.name}: unsupported if statement (an init statement or a "
                f"condition variable): {' '.join(_tokens(st)[:16])} ..."
            )
        cond, then, other = ch[0], ch[1], ch[2] if len(ch) == 3 else None
        cv = self.expr(cond, env)
        reason = self._branch_reason(cv, cond)
        decision = self._decide(cv) if reason is None else None
        if decision is not None:  # the same branch for every covered setting
            env.update(self._branch(then if decision else other, env, assignable))
            return
        on_path = reason is None
        then_env = self._branch(
            then, env, assignable, self._on_path(cv if on_path else None, True)
        )
        else_env = self._branch(
            other, env, assignable, self._on_path(cv if on_path else None, False)
        )
        for k in env:
            a, b = then_env[k], else_env[k]
            if a is b:
                continue  # neither branch sets it
            env[k] = (
                Unsupported(reason)
                if reason is not None
                else self._merge(cv, a, b, cond)
            )

    def _complex_value(self, init, env):
        """The value of an amrex::GpuComplex declaration: constructed from its real and
        imaginary parts, e.g. ``Complex z(x, y)``, or initialized by an expression."""
        if init is None:
            return sp.Integer(0)
        c = _strip(init)
        names = (K.TYPE_REF, K.TEMPLATE_REF, K.NAMESPACE_REF)
        args = [x for x in _children(c) if x.kind not in names]
        constructor = c.kind == K.CALL_EXPR and (
            c.referenced is not None and c.referenced.kind == K.CONSTRUCTOR
        )
        paren_list = c.kind == K.UNEXPOSED_EXPR and _tokens(c)[:1] == ["("]
        if not (constructor or paren_list):
            return self.expr(init, env)
        parts = [self.expr(x, env) for x in args]
        for v in parts:
            if isinstance(v, Unsupported):
                return v
        if len(parts) == 2:
            return _value(parts[0]) + sp.I * _value(parts[1])
        if len(parts) == 1:
            return _value(parts[0])
        return Unsupported(f"{self.name}: unsupported construction {_text(init)}")

    def _declaration(self, d, env, assignable):
        if d.kind in (
            K.USING_DIRECTIVE,
            K.USING_DECLARATION,
            K.TYPE_ALIAS_DECL,
            K.TYPEDEF_DECL,
        ):
            return
        if d.kind == K.UNEXPOSED_DECL:  # a structured binding, e.g. of sincos
            names = [x.spelling for x in _children(d) if x.kind == K.UNEXPOSED_DECL]
            inits = [x for x in _children(d) if x.kind != K.UNEXPOSED_DECL]
            call = _strip(inits[0]) if len(inits) == 1 else None
            if (
                call is not None
                and call.kind == K.CALL_EXPR
                and _callee_name(call) == "sincos"
                and len(names) == 2
                and len(_children(call)) == 2
            ):
                v = self.expr(_children(call)[1], env)
                if isinstance(v, Unsupported):
                    env[names[0]] = env[names[1]] = v
                else:
                    env[names[0]], env[names[1]] = sp.sin(_value(v)), sp.cos(_value(v))
                return
        if d.kind == K.VAR_DECL:
            assignable.add(d.spelling)  # a local of this body
            init = _initializer(d)
            shape = _matrix_type(d.type.get_canonical().spelling)
            if _is_complex_type(d.type):
                env[d.spelling] = self._complex_value(init, env)
                return
            if init is None:
                value = Unsupported(
                    f"{self.name}: declaration without one initializer: {_text(d)}"
                )
            elif shape is not None and _strip(init).kind == K.INIT_LIST_EXPR:
                value = self._init_list(init, shape, env)
            else:
                value = self.expr(init, env)
                if (
                    shape is not None
                    and isinstance(value, MatrixValue)
                    and ((*value.shape, value.start) != shape)
                ):
                    value = Unsupported(
                        f"{self.name}: shape or start index differs from the type: "
                        f"{_text(d)}"
                    )
            env[d.spelling] = value
            return
        # e.g. a structured binding: an error, if one of its names is used
        for name in (t for t in _tokens(d) if t.isidentifier()):
            env.setdefault(
                name, Unsupported(f"{self.name}: unsupported declaration {_text(d)}")
            )

    def _statement(self, st, env, assignable):
        k = st.kind
        if k == K.DECL_STMT:
            for d in st.get_children():
                self._declaration(d, env, assignable)
            return
        if k in (K.BINARY_OPERATOR, K.COMPOUND_ASSIGNMENT_OPERATOR):
            op = _binary_opcode(st)
            lhs, rhs = _children(st)
            lhs = _strip(lhs)
            if lhs.kind == K.CALL_EXPR:  # an entry of a matrix value, e.g. v(1) = a
                self._assign_entry(st, op, lhs, rhs, env, assignable)
                return
            if lhs.kind not in (K.DECL_REF_EXPR, K.MEMBER_REF_EXPR):
                raise TranslationError(
                    f"{self.name}: unsupported assignment target: {_text(st)}"
                )
            target = lhs.spelling or _tokens(lhs)[-1]
            base = _children(lhs)
            if base and _strip(base[0]).spelling == "refpart":
                target = f"refpart.{target}"  # a field of the reference particle
            if op not in ("=", "+=", "-=", "*=", "/="):
                raise TranslationError(f"{self.name}: no effect: {_text(st)}")
            if target not in assignable:
                raise TranslationError(
                    f"{self.name}: unsupported assignment to '{target}': {_text(st)}"
                )
            value = self.expr(rhs, env)
            if op != "=":
                value = self._binary(op[0], env[target], value)
            env[target] = value
            return
        if k == K.CALL_EXPR and _callee_name(st) in _IGNORED_CALLS:
            return
        if k == K.CALL_EXPR and _callee_name(st) in _INTEGRATORS:
            self._integrate(st, env)
            return
        if k == K.CALL_EXPR and self._own_method(st) is not None:
            self.expr(st, env)  # its effect: on its output arguments
            return
        if k == K.IF_STMT and any(
            x.kind == K.CXX_THROW_EXPR for x in st.walk_preorder()
        ):
            return  # a validity check, not part of the map
        if k == K.IF_STMT:
            self._if(st, env, assignable)
            return
        if k == K.RETURN_STMT:
            ch = _children(st)
            if ch and _strip(ch[0]).kind == K.INIT_LIST_EXPR:  # e.g. return {a, b};
                values = [self.expr(x, env) for x in _children(_strip(ch[0]))]
                env[_RETURN] = BraceList(tuple(values))
            else:
                env[_RETURN] = self.expr(ch[0], env) if ch else None
            return
        if k == K.COMPOUND_STMT:  # a nested block
            env.update(self._branch(st, env, assignable))
            return
        if k == K.NULL_STMT:
            return
        raise TranslationError(
            f"{self.name}: unsupported statement {k.name}: "
            f"'{' '.join(_tokens(st)[:16])} ...'; write the map without it"
        )

    def _translate_compute_constants(self):
        found = self._method("compute_constants", 1, optional=True)
        if found is None:
            return  # nothing cached
        params, body = found
        if params[0].spelling != "refpart":
            raise TranslationError(f"{self.name}: compute_constants(refpart) expected")
        env = {m: self._member(m) for m in self.members}
        initial = dict(env)
        self._run(body, env, set(self.members))
        self.cached = {m: env[m] for m in self.members if env[m] is not initial[m]}

    # -- the map ------------------------------------------------------------

    def forward(self, *, inline: bool = False) -> dict[str, sp.Expr]:
        """The phase-space map {x: ..., pt: ...} of the element's operator().

        inline: replace the bound reference-only members by their definitions, so
        that the map depends only on the parameters, the reference-particle values
        and the remaining members.
        """
        params, body = self._method("operator()", 8)
        names = [p.spelling for p in params]
        if names[:6] != PHASE_NAMES or names[7] != "refpart":
            raise TranslationError(f"{self.name}: operator() arguments {names}")
        env = dict(zip(PHASE_NAMES, PHASE))
        env["refpart"] = Unsupported(f"{self.name}: refpart used as a value")
        env["idcpu"] = Unsupported(f"{self.name}: the map depends on idcpu")
        self._run(body, env, set(PHASE_NAMES))
        out = {n: _value(env[n]) for n in PHASE_NAMES}
        if inline:
            for _ in range(len(self.definitions) + 1):
                out = {n: e.xreplace(self.definitions) for n, e in out.items()}
        return out

    def reference_push(self) -> dict[str, object] | None:
        """The push of the reference particle, ``operator() (RefPart & refpart)``: the
        values of the fields it assigns, {field: value}, in terms of the fields before
        it (refpart_<field>), the parameters and the members; None if the element
        defines none (a thin element: it changes nothing)."""
        found = self._method("operator()", 1, optional=True)
        if found is None:
            return None
        params, body = found
        if params[0].spelling != "refpart":
            raise TranslationError(
                f"{self.name}: operator() (RefPart & refpart) expected"
            )
        record = params[0].type.get_canonical().get_pointee().get_declaration()
        fields = [x.spelling for x in record.get_children() if x.kind == K.FIELD_DECL]
        before = {
            f"refpart.{f}": self._const(f"refpart.{f}", f"refpart_{f}") for f in fields
        }
        env = dict(before)
        self._in_reference_push = True
        try:
            self._run(body, env, set(before))
        finally:
            self._in_reference_push = False
        # a field the translation cannot express (e.g. in a branch on a parameter)
        # keeps its reason: an error only for those who read it
        return {
            k.removeprefix("refpart."): (
                env[k] if isinstance(env[k], Unsupported) else _value(env[k])
            )
            for k in before
            if env[k] is not before[k]
        }

    def reference_energy(self):
        """The reference energy after the reference push, in terms of the reference
        particle before it, the parameters and the members; None if the push leaves
        it unchanged."""
        push = self.reference_push()
        pt = None if push is None else push.get("pt")
        if pt is None:
            return None
        if isinstance(pt, Unsupported):
            raise TranslationError(f"{pt.reason}: in the reference energy of the push")
        if sp.simplify(pt - REFERENCE_ENERGY) == 0:
            return None
        return pt

    def spin_policy(self) -> str | None:
        """ "identity" if the spin push only calls the phase-space push, else None
        (no spin VJP yet)."""
        try:
            _, body = self._method("spin_and_phasespace_push", 11)
        except TranslationError:
            return None
        statements = [
            s
            for s in body.get_children()
            if not (
                s.kind == K.DECL_STMT
                and all(
                    d.kind in (K.USING_DIRECTIVE, K.USING_DECLARATION)
                    for d in s.get_children()
                )
            )
        ]
        if len(statements) == 1 and _tokens(statements[0])[:4] == [
            "(",
            "*",
            "this",
            ")",
        ]:
            return "identity"
        return None

    # -- the integration ----------------------------------------------------

    def _integrate(self, st, env):
        """A call of an integrator of Integrators.H: records the integration. The
        integrated vector holds opaque values afterwards (the result of the
        integration), which operator() may only unpack."""
        name = _callee_name(st)
        orders, maps = _INTEGRATORS[name]
        args = _children(st)[1:]
        if len(args) != (7 if orders is None else 6):
            raise TranslationError(f"{self.name}: unexpected arguments: {_text(st)}")
        vector = _strip(args[0])
        packed = env.get(vector.spelling) if vector.kind == K.DECL_REF_EXPR else None
        if not isinstance(packed, MatrixValue) or packed.shape != (6, 1):
            raise TranslationError(
                f"{self.name}: the integrator must advance a local 6-vector: {_text(st)}"
            )
        if self._integrated is not None:
            raise TranslationError(f"{self.name}: operator() integrates twice")
        outputs = [sp.Symbol(f"integrated_{i}", real=True) for i in range(6)]
        self._integrated = {
            "call": name,
            "packed": packed,
            "zin": _value(self.expr(args[1], env)),
            "zout": _value(self.expr(args[2], env)),
            "cxx_zin": self._argument_source(args[1]),
            "cxx_zout": self._argument_source(args[2]),
            "cxx_nsteps": self._argument_source(args[3]),
            "cxx_order": (
                self._argument_source(args[4]) if orders is None else str(orders[0])
            ),
            "orders": orders or (2, 4, 6),
            "maps": maps,
            "outputs": outputs,
        }
        env[vector.spelling] = MatrixValue(
            sp.ImmutableMatrix(6, 1, outputs), packed.start
        )

    def _argument_source(self, a) -> str:
        """The C++ expression of an argument of the integrator call that the generated
        VJP can evaluate in the same way: a literal or a member, also through a local
        of operator() that is initialized with one."""
        a = _strip(a)
        if a.kind == K.DECL_REF_EXPR and a.referenced is not None:
            if a.referenced.kind == K.VAR_DECL:
                init = _initializer(a.referenced)
                if init is None:
                    raise TranslationError(
                        f"{self.name}: no initializer of {a.spelling} for the integrator"
                    )
                a = _strip(init)
        allowed = self.members | {"nslice", "this"}
        unknown = [t for t in _tokens(a) if t.isidentifier() and t not in allowed]
        if unknown:
            raise TranslationError(
                f"{self.name}: an integrator argument must be a literal or computed from "
                f"members, found {unknown} in '{_text(a)}'"
            )
        return _source(a)

    def sub_map(self, name: str, entries: list[sp.Symbol], start: int = 1) -> dict:
        """The map ``name`` (e.g. map1) of the element's integrator: its outputs
        {"particle": 6 expressions, "zeval": expression} of the inputs, the vector
        with the given entries, TAU and ZEVAL."""
        params, body = self._method(name, 4)
        names = [x.spelling for x in params]
        env = {
            names[0]: TAU,
            names[1]: MatrixValue(sp.ImmutableMatrix(6, 1, entries), start),
            names[2]: ZEVAL,
            names[3]: Unsupported(f"{self.name}: refpart used as a value"),
        }
        self._run(body, env, {names[1], names[2]})
        out = env[names[1]]
        if isinstance(out, Unsupported):
            raise TranslationError(out.reason)
        return {
            "particle": [_value(out.matrix[i, 0]) for i in range(6)],
            "zeval": _value(env[names[2]]),
        }

    def integration(self) -> Integration | None:
        """The Integration of an element whose operator() pushes with an integrator of
        Integrators.H; None for an element that does not."""
        params, body = self._method("operator()", 8)
        if not any(
            x.kind == K.CALL_EXPR and _callee_name(x) in _INTEGRATORS
            for x in body.walk_preorder()
        ):
            return None
        names = [p.spelling for p in params]
        if names[:6] != PHASE_NAMES or names[7] != "refpart":
            raise TranslationError(f"{self.name}: operator() arguments {names}")
        env = dict(zip(PHASE_NAMES, PHASE))
        env["refpart"] = Unsupported(f"{self.name}: refpart used as a value")
        env["idcpu"] = Unsupported(f"{self.name}: the map depends on idcpu")
        self._integrated = None
        try:
            self._run(body, env, set(PHASE_NAMES))
            call = self._integrated
        finally:
            self._integrated = None
        if call is None:
            raise TranslationError(f"{self.name}: the integrator call is not reached")
        # the integrated vector holds the phase space, and operator() unpacks it: no
        # transformation before or after the integration (not yet supported)
        packed = [call["packed"].matrix[i, 0] for i in range(6)]
        if sorted(packed, key=str) != sorted(PHASE, key=str):
            raise TranslationError(
                f"{self.name}: the integrated vector must hold the phase space, "
                f"found {packed}"
            )
        for n, sym in zip(PHASE_NAMES, PHASE):
            if _value(env[n]) != call["outputs"][packed.index(sym)]:
                raise TranslationError(
                    f"{self.name}: operator() must assign {n} the integrated {n}, "
                    f"found {env[n]}"
                )
        integration = Integration(
            call=call["call"],
            entries=[s.name for s in packed],
            zin=call["zin"],
            zout=call["zout"],
            cxx_zin=call["cxx_zin"],
            cxx_zout=call["cxx_zout"],
            cxx_nsteps=call["cxx_nsteps"],
            cxx_order=call["cxx_order"],
            orders=tuple(call["orders"]),
        )
        for m in call["maps"]:
            integration.maps[m] = self.sub_map(m, packed, call["packed"].start)
        return integration

    def _integrated_element_map(self, integration: Integration) -> ElementMap:
        """The ElementMap of an element that pushes with an integrator."""
        exprs = [integration.zin, integration.zout]
        for outputs in integration.maps.values():
            exprs += [*outputs["particle"], outputs["zeval"]]
        symbols = set().union(*(e.free_symbols for e in exprs))
        bindings = {sym.name: cxx for _, sym, cxx in self.param_slots}
        consts = sorted((s for s in symbols if s in self.bindings), key=str)
        for s in consts:
            bindings[s.name] = self.bindings[s]
        bindings["nslice"] = _NSLICE_CXX
        uses_family = any(
            e.atoms(*family.members) for e in exprs for family in FUNCTION_FAMILIES
        )
        settings = [s for s in consts if s in self.discrete]
        cases = []
        for case in self._cases(settings):
            values = {s.name: int(v) for s, v in case.items() if s in settings}
            if values not in cases:
                cases.append(values)

        # the definitions of the cached members the maps read, and of those these read
        definitions = {}
        todo = [s for s in symbols if s in self.definitions]
        while todo:
            sym = todo.pop()
            if sym not in definitions:
                definitions[sym] = self.definitions[sym]
                todo += [
                    s for s in definitions[sym].free_symbols if s in self.definitions
                ]
        for sym in definitions:
            if sym in self.bindings and sym not in consts:
                consts.append(sym)
                bindings[sym.name] = self.bindings[sym]
        energy = self.energy_definitions(symbols)
        reference_energy = self.reference_energy()
        bindings.update(self._energy_bindings(energy, reference_energy))

        def no_forward():
            raise TranslationError(
                f"{self.name}: integrates with a runtime number of steps; "
                "its map is the integration of its maps (ElementMap.integration)"
            )

        maps = ", ".join(f"{m}()" for m in integration.maps)
        return ElementMap(
            name=self.name,
            params=[(slot, sym) for slot, sym, _ in self.param_slots],
            const_syms=consts,
            cxx_bindings=bindings,
            forward=no_forward,
            spin=None,
            extra_includes=["mixin/quad_functions.H"] if uses_family else [],
            definitions=definitions,
            source=(
                f"src/elements/{self.name}.H compute_constants() + operator() + {maps}"
            ),
            settings_cases=cases or [{}],
            complex_values=any(e.has(sp.I, Re, Im) for e in exprs),
            integration=integration,
            energy_definitions=energy,
            reference_energy=reference_energy,
        )

    def element_map(self) -> ElementMap:
        integration = self.integration()
        if integration is not None:
            return self._integrated_element_map(integration)
        fwd = self.forward()
        symbols = set().union(*(e.free_symbols for e in fwd.values()))
        bindings = {sym.name: cxx for _, sym, cxx in self.param_slots}
        consts = sorted((s for s in symbols if s in self.bindings), key=str)
        for s in consts:
            bindings[s.name] = self.bindings[s]
        bindings["nslice"] = _NSLICE_CXX
        energy = self.energy_definitions(symbols)
        reference_energy = self.reference_energy()
        bindings.update(self._energy_bindings(energy, reference_energy))
        uses_family = any(
            e.atoms(*family.members)
            for e in fwd.values()
            for family in FUNCTION_FAMILIES
        )
        # the covered values of the settings the map reads, e.g. the models
        settings = [s for s in consts if s in self.discrete]
        cases = []
        for case in self._cases(settings):
            values = {s.name: int(v) for s, v in case.items() if s in settings}
            if values not in cases:
                cases.append(values)
        return ElementMap(
            name=self.name,
            params=[(slot, sym) for slot, sym, _ in self.param_slots],
            const_syms=consts,
            cxx_bindings=bindings,
            forward=lambda: fwd,
            spin=self.spin_policy(),
            extra_includes=["mixin/quad_functions.H"] if uses_family else [],
            definitions={s: d for s, d in self.definitions.items() if s in symbols},
            source=f"src/elements/{self.name}.H compute_constants() + operator()",
            settings_cases=cases or [{}],
            complex_values=any(e.has(sp.I, Re, Im) for e in fwd.values()),
            energy_definitions=energy,
            reference_energy=reference_energy,
        )


def adjoint_param_sizes(cls) -> list[int]:
    """The adjoint_param_sizes of an element struct ([] if it declares none)."""
    for v in cls.get_children():
        if v.kind == K.VAR_DECL and v.spelling == "adjoint_param_sizes":
            init = [x for x in v.walk_preorder() if x.kind == K.INIT_LIST_EXPR]
            if not init:
                raise TranslationError(f"cannot read {_text(v)}")
            # the literals of the braces, also inside an implicit inner list of std::array
            return [
                int(_tokens(x)[0])
                for x in init[0].walk_preorder()
                if x.kind == K.INTEGER_LITERAL
            ]
    return []


def adjoint_param_names(cls) -> list[str]:
    """The adjoint_param_names of an element struct ([] if it has none)."""
    for v in cls.get_children():
        if v.kind == K.VAR_DECL and v.spelling == "adjoint_param_names":
            return [
                t.spelling.strip('"')
                for t in v.get_tokens()
                if t.kind == ci.TokenKind.LITERAL and t.spelling.startswith('"')
            ]
    return []


# -- parsing -------------------------------------------------------------------


def _require_scalar_amrex(argv, compile_commands):
    """Reject AMReX SIMD builds: their simd headers use GCC builtins libclang lacks.

    The maps are the same with and without SIMD; translate from a scalar build.
    """
    dirs = [Path(a[2:]) for a in argv if a.startswith("-I")]
    dirs += [Path(b) for a, b in zip(argv, argv[1:]) if a == "-isystem"]
    for d in dirs:
        configs = d.glob("AMReX_Config*.H") if d.is_dir() else []
        if any("#define AMREX_USE_SIMD" in c.read_text() for c in configs):
            raise UnsupportedBuild(
                f"{compile_commands}: an AMReX SIMD build; translate with the compile "
                "commands of a scalar CPU build"
            )


def clang_args(compile_commands: Path, source: str = "src/elements/Drift.cpp"):
    """libclang arguments from the build's compile command of one element source.

    A unity build has no command of its own for the element source: the one of the
    merged source of the same library has the same arguments.

    libclang uses the header search path of the build's own C++ compiler, so it sees
    the same standard library as the build. _OPENMP is defined instead of passing
    -fopenmp (libclang 18 crashes on it here); the pragmas do not affect the maps.
    """
    commands = json.loads(Path(compile_commands).read_text())
    entry = next((e for e in commands if e["file"].endswith(source)), None)
    if entry is None:  # ImpactX_UNITY_BUILD, of the CMake target "lib"
        entry = next((e for e in commands if "/lib.dir/Unity/" in e["file"]), None)
    if entry is None:
        raise TranslationError(f"{compile_commands}: no compile command for {source}")
    argv = entry.get("arguments") or shlex.split(entry["command"])
    compiler, argv = argv[0], argv[1:]
    if Path(compiler).name.startswith(("nvcc", "hipcc", "icpx", "clang-cuda")):
        raise UnsupportedBuild(
            f"{compile_commands}: needs the compile commands of a CPU build, "
            f"not of {Path(compiler).name}"
        )
    _require_scalar_amrex(argv, compile_commands)
    args, skip = [], False
    for a in argv:
        if skip:
            skip = False
            continue
        if a in ("-o", "-MF", "-MT", "-MQ"):
            skip = True
            continue
        if a == "-c" or a == entry["file"] or a.endswith((".cpp", ".cxx", ".cc")):
            continue
        if a.startswith(("-f", "-m", "-O", "-W", "-g", "-pipe")):
            continue
        args.append(a)
    # without preloaded libraries: a sanitizer for this process (LD_PRELOAD) would also
    # check the compiler, and fail it for its own memory leaks
    env = {k: v for k, v in os.environ.items() if k != "LD_PRELOAD"}
    search = subprocess.run(
        [compiler, "-x", "c++", "-std=c++20", "-E", "-v", "/dev/null"],
        capture_output=True,
        text=True,
        check=True,
        env=env,
    ).stderr.splitlines()
    begin = search.index("#include <...> search starts here:") + 1
    end = search.index("End of search list.")
    args += ["-x", "c++", "-D_OPENMP=201511", "-nostdinc", "-nostdinc++"]
    # omp.h of GCC >= 12 has the attribute __malloc__ (omp_free), with an argument that
    # clang rejects: remove it
    args += ["-D__malloc__(...)="]
    for d in search[begin:end]:
        args += ["-isystem", d.strip()]
    return args


def parse_elements(
    compile_commands: Path, repo: Path, source: str = '#include "elements/All.H"\n'
) -> dict:
    """Parse all element headers (elements/All.H) in one translation unit.

    source: the C++ code of the translation unit (in src/), by default all element
    headers; e.g. tests add their own element structs.

    Returns {name: cursor of <name>GPU} for the elements with adjoint_param_names.

    The generated <Name>_adjoint.H that the element headers include are parsed as
    empty: the translation needs only the elements' own code, and a generated header
    that is missing (a new element) or out of date must not stop its regeneration.
    """
    args = clang_args(compile_commands)
    path = str(Path(repo) / "src" / "_adjoint_translation_unit.cpp")
    unsaved = [(path, source)]
    elements_dir = Path(repo) / "src" / "elements"
    for header in sorted(elements_dir.glob("*.H")):
        for name in re.findall(r'#include\s+"(\w+_adjoint\.H)"', header.read_text()):
            unsaved.append((str(elements_dir / name), ""))
    tu = ci.Index.create().parse(path, args=args, unsaved_files=unsaved)
    errors = [d for d in tu.diagnostics if d.severity >= ci.Diagnostic.Error]
    if errors:
        raise TranslationError("libclang: " + "; ".join(map(str, errors[:5])))
    classes = {}
    for c in tu.cursor.walk_preorder():
        if (
            c.kind in (K.STRUCT_DECL, K.CLASS_DECL)
            and c.is_definition()
            and c.spelling.endswith("GPU")
            and c.semantic_parent is not None
            and c.semantic_parent.spelling == "elements"
            and adjoint_param_names(c)
        ):
            classes[c.spelling.removesuffix("GPU")] = c
    # keep the translation unit alive as long as its cursors are used
    parse_elements.translation_unit = tu
    return classes


def element_translators(compile_commands: Path, repo: Path) -> dict:
    """{name: ElementTranslator} of all elements with a VJP, sorted by name."""
    classes = parse_elements(compile_commands, repo)
    return {n: ElementTranslator(classes[n], n) for n in sorted(classes)}


def element_maps(compile_commands: Path, repo: Path) -> list[ElementMap]:
    """The ElementMaps of all elements with a VJP, translated from the C++."""
    return [
        t.element_map() for t in element_translators(compile_commands, repo).values()
    ]
