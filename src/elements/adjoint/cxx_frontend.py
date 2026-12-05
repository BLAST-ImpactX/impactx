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
  members (e.g. ``m_unit``) are constants, bound to their C++ expression
* the supported C++: arithmetic, literals (``1_prt``, ``0.5``), ``powi<N>`` (N an
  integer literal, also negative), ``sqrt``, ``abs``, trigonometric and hyperbolic
  functions, the function families of forward_maps.py (``quad_functions(z).C``,
  ...), ``amrex::SmallMatrix`` and ``SmallVector`` values (brace-list
  initialization, products, element access; a member of matrix type is one
  constant per entry), ternaries on uniform, non-differentiable conditions (e.g. a
  unit setting), and ``if (...) throw`` validity checks (skipped)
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

import json
import re
import shlex
import subprocess
from dataclasses import dataclass
from pathlib import Path

import clang.cindex as ci
import sympy as sp
from forward_maps import FUNCTION_FAMILIES, NSLICE, PHASE, ElementMap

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
    return v


def _tokens(c) -> list[str]:
    return [t.spelling for t in c.get_tokens()]


def _text(c) -> str:
    return " ".join(_tokens(c))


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


class ElementTranslator:
    """Translate one element struct (<Name>GPU) into an ElementMap."""

    def __init__(self, cls, name: str):
        self.cls = cls
        self.name = name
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
        self.cached: dict[str, object] = {}  # members set in compute_constants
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
            return self.cached[member]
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
            if c.spelling in env:
                return env[c.spelling]
            return Unsupported(f"{self.name}: unknown name '{_text(c)}'")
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
        return Unsupported(f"{self.name}: unsupported unary operator '{op}'")

    def _binary(self, op, a, b, c=None):
        for v in (a, b):
            if isinstance(v, Unsupported):
                return v
        if isinstance(a, MatrixValue) or isinstance(b, MatrixValue):
            return self._matrix_binary(op, a, b, c)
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

    def _element(self, m: MatrixValue, args, c, env):
        """The entry m(i) of a vector or m(i, j) of a matrix value."""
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
        return m.matrix[i, j]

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
        # a resolved call has the operator() reference after the object
        args = [
            x
            for x in ch[1:]
            if not (
                _strip(x).kind == K.DECL_REF_EXPR and _strip(x).spelling == "operator()"
            )
        ]
        return self._element(m, args, c, env)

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
        if isinstance(cv, Unsupported):
            return cv
        varying = _value(cv).free_symbols & (set(PHASE) | self.param_symbols)
        if varying:
            return Unsupported(
                f"{self.name}: branch on {sorted(map(str, varying))} in "
                f"'{_text(cond)}': write the map without this branch"
            )
        av, bv = self.expr(a, env), self.expr(b, env)
        for v in (av, bv):
            if isinstance(v, Unsupported):
                return v
        if any(isinstance(v, MatrixValue) for v in (cv, av, bv)):
            return Unsupported(f"{self.name}: a matrix in a conditional: {_text(cond)}")
        return sp.Piecewise((_value(av), cv), (_value(bv), True))

    def _member_expr(self, c, env):
        ch = _children(c)
        field = c.spelling or _tokens(c)[-1]
        if not ch:  # implicit this->m_*: its current value in this body, if any
            v = env[field] if field in env else self._member(field)
            return self._bind_reference_only(field, v)
        base = _strip(ch[0])
        if base.kind == K.DECL_REF_EXPR and base.spelling == "refpart":
            return self._const(f"refpart.{field}", f"refpart_{field}")
        if base.kind == K.DECL_REF_EXPR and base.spelling in env:
            v = env[base.spelling]
            if isinstance(v, FamilyValue):
                return v.field(field)
            if isinstance(v, Unsupported):
                return v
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
                return self._const(f"refpart.{name}()", f"refpart_{name}")
            if not base and name == "nslice":
                return NSLICE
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
        return Unsupported(f"{self.name}: unsupported call {_text(c)}")

    # -- statements ---------------------------------------------------------

    def _run(self, body, env, assignable):
        """Evaluate the statements of a function body in order."""
        for st in body.get_children():
            self._statement(st, env, assignable)

    def _declaration(self, d, env, assignable):
        if d.kind in (K.USING_DIRECTIVE, K.USING_DECLARATION):
            return
        if d.kind == K.VAR_DECL:
            assignable.add(d.spelling)  # a local of this body
            init = _initializer(d)
            shape = _matrix_type(d.type.get_canonical().spelling)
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
            if lhs.kind not in (K.DECL_REF_EXPR, K.MEMBER_REF_EXPR):
                raise TranslationError(
                    f"{self.name}: unsupported assignment target: {_text(st)}"
                )
            target = lhs.spelling or _tokens(lhs)[-1]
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
        if k == K.IF_STMT and any(
            x.kind == K.CXX_THROW_EXPR for x in st.walk_preorder()
        ):
            return  # a validity check, not part of the map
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

    def element_map(self) -> ElementMap:
        fwd = self.forward()
        symbols = set().union(*(e.free_symbols for e in fwd.values()))
        bindings = {sym.name: cxx for _, sym, cxx in self.param_slots}
        consts = sorted((s for s in symbols if s in self.bindings), key=str)
        for s in consts:
            bindings[s.name] = self.bindings[s]
        bindings["nslice"] = "nslice()"
        uses_family = any(
            e.atoms(*family.members)
            for e in fwd.values()
            for family in FUNCTION_FAMILIES
        )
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

    libclang uses the header search path of the build's own C++ compiler, so it sees
    the same standard library as the build. _OPENMP is defined instead of passing
    -fopenmp (libclang 18 crashes on it here); the pragmas do not affect the maps.
    """
    commands = json.loads(Path(compile_commands).read_text())
    entry = next((e for e in commands if e["file"].endswith(source)), None)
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
    search = subprocess.run(
        [compiler, "-x", "c++", "-std=c++20", "-E", "-v", "/dev/null"],
        capture_output=True,
        text=True,
        check=True,
    ).stderr.splitlines()
    begin = search.index("#include <...> search starts here:") + 1
    end = search.index("End of search list.")
    args += ["-x", "c++", "-D_OPENMP=201511", "-nostdinc", "-nostdinc++"]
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
