#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Axel Huebl
# License: BSD-3-Clause
#
# -*- coding: utf-8 -*-
"""
A MAD-X parser that aims to be compliant with the upstream MAD-X format.

References:
    - https://mad.web.cern.ch/mad/webguide/manual.html
    - https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/master/doc/latexuguide/format.tex
    - https://github.com/MethodicalAcceleratorDesign/MAD-X/blob/master/src/mad_parse.c (and related files)
"""

import copy
import math
import os
import random
import warnings
from dataclasses import dataclass, field
from enum import Enum, auto
from typing import Any, Optional


class MADXParserError(Exception):
    """Base exception for MAD-X parser errors."""

    pass


class MADXInputError(MADXParserError):
    """Error in MAD-X input syntax or semantics."""

    def __init__(self, message, line_number=None, context=None, file=None):
        self.message = message
        self.line_number = line_number
        self.context = context
        self.file = file
        super().__init__(self._format_message())

    def _format_message(self):
        msg = self.message
        loc = ""
        if self.file:
            loc = self.file
        if self.line_number is not None:
            loc = f"{loc}:{self.line_number}" if loc else f"Line {self.line_number}"
        if loc:
            msg = f"{loc}: {msg}"
        if self.context:
            msg = f"{msg}\n  Context: {self.context}"
        return msg


class MADXInputWarning(UserWarning):
    """Warning for non-fatal MAD-X input issues."""

    pass


# Custom format for MADXInputWarning: omit the source line that Python prints by default
_original_formatwarning = warnings.formatwarning


def _madx_formatwarning(message, category, filename, lineno, line=None):
    if issubclass(category, MADXInputWarning):
        return f"[WARNING MADXParser] {str(message)}\n"
    return _original_formatwarning(message, category, filename, lineno, line)


warnings.formatwarning = _madx_formatwarning


class _ReturnStatement(Exception):
    """Internal signal that a RETURN statement was encountered in a CALL'd file."""

    pass


# =============================================================================
# Token Types
# =============================================================================


class TokenType(Enum):
    """Token types for the MAD-X lexer."""

    # Literals
    NUMBER = auto()
    STRING = auto()
    IDENTIFIER = auto()

    # Operators
    PLUS = auto()
    MINUS = auto()
    STAR = auto()
    SLASH = auto()
    CARET = auto()
    EQUALS = auto()
    COLON_EQUALS = auto()
    COLON = auto()
    COMMA = auto()
    SEMICOLON = auto()
    LPAREN = auto()
    RPAREN = auto()
    LBRACE = auto()
    RBRACE = auto()
    ARROW = auto()  # ->
    LT = auto()  # <
    GT = auto()  # >
    AND = auto()  # &&
    OR = auto()  # ||

    # Special
    EOF = auto()
    NEWLINE = auto()


@dataclass
class Token:
    """A token from the MAD-X lexer."""

    type: TokenType
    value: Any
    line: int
    column: int
    file: Optional[str] = None  # input file of the token, for messages
    text: Optional[str] = None  # source spelling, e.g., "K1" or "3" for value 3.0

    @property
    def spelling(self) -> str:
        """The token as written in the input."""
        return self.text if self.text is not None else str(self.value)

    def __repr__(self):
        return f"Token({self.type.name}, {self.value!r}, line={self.line})"


# =============================================================================
# Lexer
# =============================================================================


class MADXLexer:
    """
    Lexer (tokenizer) for MAD-X input.

    Handles:
    - Single-line comments (! or //)
    - Multi-line comments (/* ... */)
    - Case insensitivity (except for quoted strings)
    - Numbers (integer, real, scientific notation)
    - Identifiers
    - Operators and delimiters
    """

    def __init__(self, text: str, file: Optional[str] = None, line: int = 1):
        """
        :param text: MAD-X input
        :param file: file name of the input, for messages
        :param line: line number of the first line of ``text`` in ``file``
        """
        self.text = text
        self.pos = 0
        self.line = line
        self.column = 1
        self.length = len(text)
        self.file = file

    def _peek(self, offset: int = 0) -> Optional[str]:
        """Look at character at current position + offset."""
        pos = self.pos + offset
        if pos < self.length:
            return self.text[pos]
        return None

    def _advance(self) -> Optional[str]:
        """Advance position and return the character."""
        if self.pos >= self.length:
            return None
        char = self.text[self.pos]
        self.pos += 1
        if char == "\n":
            self.line += 1
            self.column = 1
        else:
            self.column += 1
        return char

    def _skip_whitespace(self):
        """Skip whitespace characters (but not newlines for statement tracking)."""
        while self.pos < self.length and self.text[self.pos] in " \t\r\n":
            self._advance()

    def _skip_comment(self) -> bool:
        """Skip comments. Returns True if a comment was skipped."""
        # Single-line comment with !
        if self._peek() == "!":
            while self._peek() is not None and self._peek() != "\n":
                self._advance()
            return True

        # Single-line comment with //
        if self._peek() == "/" and self._peek(1) == "/":
            while self._peek() is not None and self._peek() != "\n":
                self._advance()
            return True

        # Multi-line comment /* ... */
        if self._peek() == "/" and self._peek(1) == "*":
            self._advance()  # /
            self._advance()  # *
            while self.pos < self.length:
                if self._peek() == "*" and self._peek(1) == "/":
                    self._advance()  # *
                    self._advance()  # /
                    return True
                self._advance()
            raise MADXInputError(
                "Unterminated multi-line comment", self.line, file=self.file
            )

        return False

    def _read_number(self) -> Token:
        """Read a number (integer, real, or scientific notation)."""
        start_line = self.line
        start_col = self.column
        chars = []

        # Optional leading sign is handled by the parser, not lexer
        # Read integer part
        while self._peek() is not None and self._peek().isdigit():
            chars.append(self._advance())

        # Decimal point
        if self._peek() == ".":
            chars.append(self._advance())
            while self._peek() is not None and self._peek().isdigit():
                chars.append(self._advance())

        # Only consume an exponent if it has digits. In an unquoted string
        # such as TYPE=2ENTRY the E starts the next token.
        if self._peek() in ("E", "e", "D", "d"):
            signed = self._peek(1) in ("+", "-")
            digit = self._peek(2 if signed else 1)
            if digit is not None and digit.isdigit():
                chars.append(self._advance())
                if signed:
                    chars.append(self._advance())
                while self._peek() is not None and self._peek().isdigit():
                    chars.append(self._advance())

        value_str = "".join(chars).upper().replace("D", "E")
        try:
            value = float(value_str)
        except ValueError:
            raise MADXInputError(
                f"Invalid number: {value_str}", start_line, file=self.file
            )

        return Token(TokenType.NUMBER, value, start_line, start_col)

    def _read_string(self) -> Token:
        """Read a quoted string."""
        start_line = self.line
        start_col = self.column
        quote = self._advance()  # ' or "
        chars = []

        while self._peek() is not None and self._peek() != quote:
            if self._peek() == "\n":
                raise MADXInputError("Unterminated string", start_line, file=self.file)
            chars.append(self._advance())

        if self._peek() is None:
            raise MADXInputError("Unterminated string", start_line, file=self.file)

        self._advance()  # closing quote
        return Token(TokenType.STRING, "".join(chars), start_line, start_col)

    def _read_identifier(self) -> Token:
        """Read an identifier (converted to lowercase)."""
        start_line = self.line
        start_col = self.column
        chars = []

        # First character must be a letter, underscore, or $ (macro argument)
        if self._peek() is not None and (
            self._peek().isalpha() or self._peek() in "_$"
        ):
            chars.append(self._advance())

        # Subsequent characters: letters, digits, underscore, period,
        # and % as in beam%sequence->energy
        while self._peek() is not None and (
            self._peek().isalnum() or self._peek() in "_.%"
        ):
            chars.append(self._advance())

        # MAD-X is case-insensitive for identifiers
        value = "".join(chars).lower()
        return Token(TokenType.IDENTIFIER, value, start_line, start_col)

    def tokenize(self) -> list[Token]:
        """Tokenize the entire input."""
        tokens = []

        while self.pos < self.length:
            # Skip whitespace and comments
            self._skip_whitespace()
            while self._skip_comment():
                self._skip_whitespace()

            if self.pos >= self.length:
                break

            char = self._peek()
            start_line = self.line
            start_col = self.column
            start_pos = self.pos
            count = len(tokens)

            # Number
            if char.isdigit() or (
                char == "." and self._peek(1) and self._peek(1).isdigit()
            ):
                tokens.append(self._read_number())

            # String
            elif char in "\"'":
                tokens.append(self._read_string())

            # Identifier ($ prefix for macro arguments)
            elif char.isalpha() or char in "_$":
                tokens.append(self._read_identifier())

            # Two-character operators
            elif char == ":" and self._peek(1) == "=":
                self._advance()
                self._advance()
                tokens.append(
                    Token(TokenType.COLON_EQUALS, ":=", start_line, start_col)
                )

            elif char == "-" and self._peek(1) == ">":
                self._advance()
                self._advance()
                tokens.append(Token(TokenType.ARROW, "->", start_line, start_col))

            # Single-character operators
            elif char == "+":
                self._advance()
                tokens.append(Token(TokenType.PLUS, "+", start_line, start_col))

            elif char == "-":
                self._advance()
                tokens.append(Token(TokenType.MINUS, "-", start_line, start_col))

            elif char == "*":
                self._advance()
                tokens.append(Token(TokenType.STAR, "*", start_line, start_col))

            elif char == "/":
                self._advance()
                tokens.append(Token(TokenType.SLASH, "/", start_line, start_col))

            elif char == "^":
                self._advance()
                tokens.append(Token(TokenType.CARET, "^", start_line, start_col))

            elif char == "=":
                self._advance()
                tokens.append(Token(TokenType.EQUALS, "=", start_line, start_col))

            elif char == ":":
                self._advance()
                tokens.append(Token(TokenType.COLON, ":", start_line, start_col))

            elif char == ",":
                self._advance()
                tokens.append(Token(TokenType.COMMA, ",", start_line, start_col))

            elif char == ";":
                self._advance()
                tokens.append(Token(TokenType.SEMICOLON, ";", start_line, start_col))

            elif char == "(":
                self._advance()
                tokens.append(Token(TokenType.LPAREN, "(", start_line, start_col))

            elif char == ")":
                self._advance()
                tokens.append(Token(TokenType.RPAREN, ")", start_line, start_col))

            elif char == "{":
                self._advance()
                tokens.append(Token(TokenType.LBRACE, "{", start_line, start_col))

            elif char == "}":
                self._advance()
                tokens.append(Token(TokenType.RBRACE, "}", start_line, start_col))

            elif char == "<":
                self._advance()
                tokens.append(Token(TokenType.LT, "<", start_line, start_col))

            elif char == ">":
                self._advance()
                tokens.append(Token(TokenType.GT, ">", start_line, start_col))

            elif char == "&" and self._peek(1) == "&":
                self._advance()
                self._advance()
                tokens.append(Token(TokenType.AND, "&&", start_line, start_col))

            elif char == "&":
                # MAD-X line continuation: '&' at end-of-line joins the next line.
                self._advance()
                while self._peek() in (" ", "\t", "\r"):
                    self._advance()
                self._skip_comment()
                if self._peek() == "\n":
                    self._advance()
                elif self._peek() is not None:
                    raise MADXInputError(
                        "'&' is only valid as a line-continuation marker "
                        "at end of line",
                        start_line,
                        file=self.file,
                    )

            elif char == "|" and self._peek(1) == "|":
                self._advance()
                self._advance()
                tokens.append(Token(TokenType.OR, "||", start_line, start_col))

            else:
                raise MADXInputError(
                    f"Unexpected character: {char!r}", start_line, file=self.file
                )

            if len(tokens) > count:
                tokens[-1].text = self.text[start_pos : self.pos]

        tokens.append(Token(TokenType.EOF, None, self.line, self.column))
        for token in tokens:
            token.file = self.file
        return tokens


# =============================================================================
# Expression AST and Evaluator
# =============================================================================


@dataclass
class Expression:
    """Base class for expressions."""

    pass


@dataclass
class NumberExpr(Expression):
    """A literal number."""

    value: float


@dataclass
class StringExpr(Expression):
    """A literal string."""

    value: str


@dataclass
class VariableExpr(Expression):
    """A variable reference."""

    name: str


@dataclass
class AttributeExpr(Expression):
    """Element/command attribute access (element->attribute)."""

    element: str
    attribute: str


@dataclass
class UnaryExpr(Expression):
    """Unary operation (+x, -x)."""

    operator: str
    operand: Expression


@dataclass
class BinaryExpr(Expression):
    """Binary operation (x op y)."""

    operator: str
    left: Expression
    right: Expression


@dataclass
class FunctionExpr(Expression):
    """Function call."""

    name: str
    arguments: list[Expression]


@dataclass
class ListExpr(Expression):
    """A list of elements (for LINE definitions)."""

    elements: list


# =============================================================================
# Parser
# =============================================================================


class MADXExpressionParser:
    """
    Parser for MAD-X expressions.

    Implements operator precedence:
    1. ^ (exponentiation)
    2. + - (sign, applies to the whole power: -a^b is -(a^b))
    3. * / (multiplication, division)
    4. + - (addition, subtraction)

    A sign is accepted at the start of an operand: at the start of an expression,
    a list element, a function argument or a comparison operand, and after an
    opening parenthesis. MAD-X does not evaluate the following forms as written,
    so they raise a MADXInputError that asks for parentheses:

    - a sign directly after an operator or another sign, as in a*-b, a^-b, a--b
      or --a: MAD-X rejects these outside of parentheses and computes another
      value inside of them, e.g., (3*-2) is -2;
    - a chained power, a^b^c: MAD-X evaluates it from the left, (a^b)^c, unlike
      the usual a^(b^c).
    """

    # MAD-X built-in functions
    FUNCTIONS = {
        "sqrt": (1, math.sqrt),
        "log": (1, math.log),
        "log10": (1, math.log10),
        "exp": (1, math.exp),
        "sin": (1, math.sin),
        "cos": (1, math.cos),
        "tan": (1, math.tan),
        "asin": (1, math.asin),
        "acos": (1, math.acos),
        "atan": (1, math.atan),
        "sinh": (1, math.sinh),
        "cosh": (1, math.cosh),
        "tanh": (1, math.tanh),
        "abs": (1, abs),
        "floor": (1, math.floor),
        "ceil": (1, math.ceil),
        "round": (1, round),
        "sinc": (1, lambda x: 1.0 if x == 0 else math.sin(x) / x),
        "erf": (1, math.erf),
        "erfc": (1, math.erfc),
        "frac": (1, lambda x: math.modf(x)[0]),
        "atan2": (2, math.atan2),
        "max": (2, max),
        "min": (2, min),
        "mod": (2, math.fmod),
        "ranf": (0, lambda: random.random()),
        "gauss": (0, lambda: random.gauss(0, 1)),
        "tgauss": (
            1,
            # zero for a cut that is not positive, also NaN, as in MAD-X
            lambda cut: (
                next(s for s in iter(lambda: random.gauss(0, 1), None) if abs(s) < cut)
                if cut > 0.0
                else 0.0
            ),
        ),
    }

    def __init__(self, tokens: list[Token], file: Optional[str] = None):
        self.tokens = tokens
        self.pos = 0
        self.file = file

    def _current(self) -> Token:
        """Get current token."""
        if self.pos < len(self.tokens):
            return self.tokens[self.pos]
        return self.tokens[-1]  # EOF

    def _peek(self, offset: int = 0) -> Token:
        """Look ahead at token."""
        pos = self.pos + offset
        if pos < len(self.tokens):
            return self.tokens[pos]
        return self.tokens[-1]

    def _advance(self) -> Token:
        """Advance and return current token."""
        token = self._current()
        if self.pos < len(self.tokens) - 1:
            self.pos += 1
        return token

    def _expect(self, *types: TokenType) -> Token:
        """Expect one of the given token types."""
        token = self._current()
        if token.type not in types:
            expected = " or ".join(t.name for t in types)
            raise MADXInputError(
                f"Expected {expected}, got {token.type.name}",
                token.line,
                file=self.file,
            )
        return self._advance()

    def parse_expression(self) -> Expression:
        """Parse one expression, leaving the next token for the caller."""
        return self._parse_additive()

    def parse_complete_expression(self, hint: str = "missing operator?") -> Expression:
        """Parse an expression and reject any unused tokens.

        :param hint: the likely cause of an unused token, for the message
        """
        expr = self.parse_expression()
        token = self._current()
        if token.type != TokenType.EOF:
            raise MADXInputError(
                f"Unexpected token {token.spelling!r} after expression ({hint})",
                token.line,
                file=token.file or self.file,
            )
        return expr

    def _reject_sign(self, op: Token, leading: bool = False):
        """Raise if a sign directly follows the operator or leading sign ``op``."""
        sign = self._current()
        if sign.type in (TokenType.PLUS, TokenType.MINUS):
            pattern = f'"{op.value}{sign.value}"'
            if leading:
                what = f"two signs in a row, {pattern}, are"
                left = op.value
            else:
                what = f"a sign directly after an operator, {pattern}, is"
                left = f"a{op.value}"
            s = sign.value
            if self._signed_operand_is_power():
                # a^(-b)^c would be a chained power
                power = f"{left}(({s}b)^c)" if op.value == "^" else f"{left}({s}b)^c"
                example = f"{left}({s}b^c) for {s}(b^c), or {power} for ({s}b)^c"
            else:
                example = f"{left}({s}b)"
            madx = "(--2)" if leading else "(3*-2)"
            raise MADXInputError(
                f"{what} not supported: MAD-X rejects this form outside of parentheses "
                f"and computes another value inside of them, e.g., {madx} is -2 in MAD-X. "
                f"Put the sign and its operand in parentheses: {example}.",
                sign.line,
                file=self.file,
            )

    def _signed_operand_is_power(self) -> bool:
        """Whether the operand after the current sign is a power, as in -b^c."""
        start = self.pos
        try:
            self._advance()  # sign
            self._parse_primary()
            return self._current().type == TokenType.CARET
        except MADXInputError:
            return False
        finally:
            self.pos = start

    def _parse_additive(self) -> Expression:
        """Parse additive expression (+ -)."""
        left = self._parse_multiplicative()

        while self._current().type in (TokenType.PLUS, TokenType.MINUS):
            op = self._advance()
            self._reject_sign(op)
            right = self._parse_multiplicative()
            left = BinaryExpr(op.value, left, right)

        return left

    def _parse_multiplicative(self) -> Expression:
        """Parse multiplicative expression (* /)."""
        left = self._parse_unary()

        while self._current().type in (TokenType.STAR, TokenType.SLASH):
            op = self._advance()
            self._reject_sign(op)
            right = self._parse_unary()
            left = BinaryExpr(op.value, left, right)

        return left

    def _parse_unary(self) -> Expression:
        """Parse unary expression (+x, -x), where x is a whole power."""
        if self._current().type in (TokenType.PLUS, TokenType.MINUS):
            op = self._advance()
            self._reject_sign(op, leading=True)
            return UnaryExpr(op.value, self._parse_power())

        return self._parse_power()

    def _parse_power(self) -> Expression:
        """Parse power expression (^) with a single exponent."""
        base = self._parse_primary()
        if self._current().type != TokenType.CARET:
            return base

        op = self._advance()
        self._reject_sign(op)
        exponent = self._parse_primary()

        if self._current().type == TokenType.CARET:
            raise MADXInputError(
                'a chained power, "a^b^c", is not supported: MAD-X evaluates it from '
                "the left, (a^b)^c, unlike the usual a^(b^c). Add parentheses for the "
                "order you mean.",
                self._current().line,
                file=self.file,
            )

        return BinaryExpr("^", base, exponent)

    def _parse_primary(self) -> Expression:
        """Parse primary expression (numbers, variables, function calls, parenthesized)."""
        token = self._current()

        # Number literal
        if token.type == TokenType.NUMBER:
            self._advance()
            return NumberExpr(token.value)

        # String literal
        if token.type == TokenType.STRING:
            self._advance()
            return StringExpr(token.value)

        # Parenthesized expression or line element list
        if token.type == TokenType.LPAREN:
            self._advance()
            # Check if this is a list (for LINE definitions)
            expr = self._parse_additive()
            if self._current().type == TokenType.COMMA:
                # This is a list
                elements = [expr]
                while self._current().type == TokenType.COMMA:
                    self._advance()
                    elements.append(self._parse_additive())
                self._expect(TokenType.RPAREN)
                return ListExpr(elements)
            self._expect(TokenType.RPAREN)
            return expr

        # Identifier (variable, function call, or attribute access)
        if token.type == TokenType.IDENTIFIER:
            name = self._advance().value

            # Function call
            if self._current().type == TokenType.LPAREN:
                self._advance()
                args = []
                if self._current().type != TokenType.RPAREN:
                    args.append(self.parse_expression())
                    while self._current().type == TokenType.COMMA:
                        self._advance()
                        args.append(self.parse_expression())
                self._expect(TokenType.RPAREN)
                return FunctionExpr(name, args)

            # Attribute access (element->attribute)
            if self._current().type == TokenType.ARROW:
                self._advance()
                attr = self._expect(TokenType.IDENTIFIER).value
                return AttributeExpr(name, attr)

            # Simple variable
            return VariableExpr(name)

        # Array literal: {expr, expr, ...}
        if token.type == TokenType.LBRACE:
            self._advance()
            elements = []
            if self._current().type != TokenType.RBRACE:
                elements.append(self._parse_additive())
                while self._current().type == TokenType.COMMA:
                    self._advance()
                    elements.append(self._parse_additive())
            self._expect(TokenType.RBRACE)
            return ListExpr(elements)

        raise MADXInputError(
            f"Unexpected token in expression: {token.type.name}",
            token.line,
            file=self.file,
        )


# =============================================================================
# Symbol Table and Evaluation Context
# =============================================================================


@dataclass
class Variable:
    """A variable in the symbol table."""

    name: str
    value: Any
    expression: Optional[Expression] = None  # For deferred evaluation
    deferred: bool = False
    constant: bool = False


@dataclass
class Element:
    """A MAD-X element definition."""

    name: str
    type: str
    attributes: dict[str, Any] = field(default_factory=dict)
    attribute_exprs: dict[str, Expression] = field(default_factory=dict)


@dataclass
class Line:
    """A MAD-X LINE definition."""

    name: str
    elements: list  # List of element names or (multiplier, name) tuples


# MAD-X constants, from `src/mad_dict.c`, that the beam defaults depend on
EMASS = 0.51099895000e-3  # GeV
CLIGHT = 299792458.0  # m/s
QELECT = 1.602176634e-19  # A.s

# Numeric parameters of the MAD-X `beam` command, from `src/mad_dict.c`, that
# `beam->name` reads directly
BEAM_VALUES = (
    "mass",
    "charge",
    "energy",
    "pc",
    "gamma",
    "beta",
    "brho",
    "ex",
    "exn",
    "ey",
    "eyn",
    "et",
    "sigt",
    "sige",
    "kbunch",
    "npart",
    "bcurrent",
    "circ",
    "dtbyds",
    "deltap",
    "alfa",
    "u0",
    "qs",
    "arad",
    "bv",
    "bunched",
    "radiate",
    "n1min",
)
# All parameters of the MAD-X `beam` command
BEAM_PARAMETERS = (*BEAM_VALUES, "freq0", "pdamp", "particle", "sequence")


# MAD-X computes with C doubles and continues with infinities and NaN, where the
# Python operations and math functions raise or return a complex number.
def _c_divide(numerator: float, denominator: float) -> float:
    """`numerator / denominator` in C."""
    if denominator != 0.0:
        return numerator / denominator
    if numerator == 0.0 or math.isnan(numerator):
        return math.nan
    return math.copysign(math.inf, numerator) * math.copysign(1.0, denominator)


def _c_sqrt(value: float) -> float:
    """`sqrt(value)` in C."""
    return math.sqrt(value) if value >= 0.0 else math.nan


def _c_pow(base: float, exponent: float) -> float:
    """`pow(base, exponent)` in C."""
    try:
        result = base**exponent
    except ZeroDivisionError:
        return math.inf
    except OverflowError:
        return -math.inf if base < 0.0 and exponent % 2.0 == 1.0 else math.inf
    return math.nan if isinstance(result, complex) else result


def _c_math_result(name: str, args: list, error: Exception) -> float:
    """What the C function `name` returns for the arguments a Python one raises on."""
    if isinstance(error, OverflowError):
        return math.inf if name == "cosh" else math.copysign(math.inf, args[0])
    if name in ("log", "log10") and args[0] == 0.0:
        return -math.inf
    return math.nan


@dataclass
class Beam:
    """A MAD-X beam: the result of its BEAM commands.

    The defaults are those of the MAD-X `beam` command in `src/mad_dict.c`.
    """

    # Whether a BEAM or RESBEAM command named this beam (MAD-X `beam_def`).
    # MAD-X stops on a sequence whose beam was never named.
    defined: bool = False
    particle: str = "positron"
    mass: float = EMASS  # rest energy [GeV]
    charge: float = 1.0  # [e]
    energy: float = 1.0  # total energy [GeV]
    # Whether `energy` came from a BEAM command or is the MAD-X default above.
    # Consumers that would silently produce wrong physics from an assumed
    # energy, rather than a merely imprecise one, check this first.
    energy_is_explicit: bool = False
    freq0: float = 0.0  # revolution frequency [Hz]
    circ: float = 0.0  # circumference [m]
    # BV flag: +1 for forward sequence direction (default), -1 for reversed.
    # MAD-X stores this on each element node as `other_bv` and multiplies it
    # into bend angles, solenoid strengths, kicker kicks, and RF voltages.
    bv: float = 1.0
    # Read only through `beam->name`
    ex: float = 1.0
    ey: float = 1.0
    et: float = 1.0e-3
    sigt: float = 1.0
    sige: float = 1.0e-3
    kbunch: float = 1.0
    npart: float = 1.0
    bcurrent: float = 0.0
    bunched: float = 1.0
    radiate: float = 0.0
    # A BEAM command does not change these
    dtbyds: float = 0.0
    deltap: float = 0.0
    u0: float = 0.0
    qs: float = 0.0
    n1min: float = -1.0
    # Set by `set_energy`
    pc: float = 0.0  # momentum [GeV/c]
    gamma: float = 0.0
    beta: float = 0.0
    brho: float = 0.0  # magnetic rigidity [T m]
    exn: float = 0.0
    eyn: float = 0.0
    alfa: float = 0.0
    arad: float = 0.0

    def __post_init__(self):
        self.set_energy("energy", self.energy)

    def set_energy(self, attr: str, value: float):
        """Set the quantities that follow from the mass, the charge and one energy
        parameter (`energy`, `pc`, `gamma`, `beta` or `brho`), which is kept as stated.
        """
        mass = self.mass
        pc_per_brho = abs(self.charge) * CLIGHT * 1.0e-9

        if attr == "pc":
            pc = value
            energy = math.hypot(pc, mass)
        elif attr == "brho":
            pc = value * pc_per_brho
            energy = math.hypot(pc, mass)
        else:
            if attr == "energy":
                energy = value
            elif attr == "gamma":
                energy = value * mass
            else:  # beta
                energy = mass * _c_divide(1.0, _c_sqrt(1.0 - value * value))
            pc = _c_sqrt((energy - mass) * (energy + mass))

        self.energy = energy
        self.pc = pc
        self.gamma = value if attr == "gamma" else energy / mass
        self.beta = value if attr == "beta" else _c_divide(pc, energy)
        self.brho = value if attr == "brho" else pc / pc_per_brho
        self.exn = self.ex * self.beta * self.gamma
        self.eyn = self.ey * self.beta * self.gamma
        self.alfa = _c_divide(1.0, self.gamma * self.gamma)
        self.arad = 1.0e-16 * self.charge**2 * QELECT * CLIGHT**2 / mass

    @property
    def is_physical(self) -> bool:
        """Whether this can be a reference particle, unlike all that MAD-X accepts."""
        return (
            self.mass > 0.0
            and math.isfinite(self.charge)
            and math.isfinite(self.energy)
            and self.energy >= self.mass
        )


class EvaluationContext:
    """
    Context for evaluating expressions.

    Holds variables, elements, lines, and provides expression evaluation.
    """

    # MAD-X predefined constants, from `src/mad_dict.c`
    PREDEFINED_CONSTANTS = {
        "pi": math.pi,
        "twopi": 2 * math.pi,
        "degrad": 180.0 / math.pi,
        "raddeg": math.pi / 180.0,
        "e": math.e,
        "amu0": 4.0e-7 * math.pi,
        "emass": EMASS,  # GeV
        "pmass": 0.93827208816,  # GeV
        "nmass": 0.93956542052,  # GeV
        "umass": 0.93149410242,  # GeV
        "mumass": 0.1056583755,  # GeV
        "clight": CLIGHT,  # m/s
        "qelect": QELECT,  # A.s
        "hbar": 6.582119569e-25,  # GeV.s
        "erad": 2.8179403262e-15,  # m
        "prad": 2.8179403262e-15 * 0.51099895000e-3 / 0.93827208816,  # m
        # Compatibility aliases
        "true": 1.0,
        "false": 0.0,
    }

    # MAD-X particles, from `src/mad_dict.c`: rest energy [GeV] and charge [e]
    PARTICLES = {
        "positron": (PREDEFINED_CONSTANTS["emass"], 1.0),
        "electron": (PREDEFINED_CONSTANTS["emass"], -1.0),
        "proton": (PREDEFINED_CONSTANTS["pmass"], 1.0),
        "antiproton": (PREDEFINED_CONSTANTS["pmass"], -1.0),
        "posmuon": (PREDEFINED_CONSTANTS["mumass"], 1.0),
        "negmuon": (PREDEFINED_CONSTANTS["mumass"], -1.0),
        "ion": (PREDEFINED_CONSTANTS["nmass"], 1.0),
    }

    def __init__(self):
        self.variables: dict[str, Variable] = {}
        self.elements: dict[str, Element] = {}
        self.lines: dict[str, Line] = {}
        # MAD-X global OPTION state (subset with defaults from user guide).
        # Stored as numeric values for compatibility with MAD-X true/false handling.
        self.options: dict[str, Any] = {
            "rbarc": 1.0,
            "thin_foc": 1.0,
        }
        self.macros: dict[
            str, tuple[list[str], str]
        ] = {}  # name -> (params, body_text)
        self.beams: dict[Optional[str], Beam] = {None: Beam()}  # key=sequence name
        self.selected_sequence: Optional[str] = None
        # The error for the last USE, if it named an unknown sequence
        self.unknown_use_error: Optional[MADXInputError] = None

        # Tracking for warning messages (updated by the parser)
        self.current_file: Optional[str] = None
        self.current_line: Optional[int] = None

        # Initialize predefined constants
        for name, value in self.PREDEFINED_CONSTANTS.items():
            self.variables[name] = Variable(name, value, constant=True)

    @property
    def beam(self) -> Beam:
        """Get the beam for the selected sequence, falling back to default."""
        if self.selected_sequence and self.selected_sequence in self.beams:
            return self.beams[self.selected_sequence]
        return self.beams[None]

    def _warn(self, message: str):
        """Emit a warning with current file and line context."""
        loc = ""
        if self.current_file:
            loc = self.current_file
            if self.current_line is not None:
                loc += f":{self.current_line}"
            loc += ": "
        warnings.warn(f"{loc}{message}", MADXInputWarning)

    def _error(self, message: str) -> MADXInputError:
        """Create a MADXInputError with current file and line context."""
        return MADXInputError(
            message, line_number=self.current_line, file=self.current_file
        )

    def set_variable(
        self,
        name: str,
        value: Any = None,
        expression: Expression = None,
        deferred: bool = False,
        constant: bool = False,
    ):
        """Set a variable value."""
        name = name.lower()

        # A constant keeps its value, and MAD-X continues
        if name in self.variables and self.variables[name].constant:
            self._warn(f"ignored: attempt to redefine constant: {name}")
            return

        if deferred and expression is not None:
            self.variables[name] = Variable(
                name, None, expression, deferred=True, constant=constant
            )
        else:
            if expression is not None:
                value = self.evaluate(expression)
            self.variables[name] = Variable(
                name, value, expression, deferred=False, constant=constant
            )

    def get_variable(self, name: str) -> Any:
        """Get a variable value, evaluating deferred expressions."""
        name = name.lower()
        if name not in self.variables:
            # Ok to not warn, very common assumption in MAD-X:
            # self._warn(f"Undefined variable '{name}', using 0.0")
            return 0.0

        var = self.variables[name]
        if var.deferred and var.expression is not None:
            return self.evaluate(var.expression)
        return var.value

    def _referenced_beam(self, name: str) -> Beam:
        """The beam of `beam` or `beam%sequence`.

        `beam` is the default beam, as is the beam of a sequence that has none.
        """
        _, _, sequence_name = name.partition("%")
        return self.beams.get(sequence_name or None, self.beams[None])

    def get_beam_attribute(self, name: str, attr_name: str) -> float:
        """Value of `beam->attr` or `beam%sequence->attr`."""
        beam = self._referenced_beam(name)

        if attr_name == "freq0":  # MHz in MAD-X
            return beam.freq0 * 1.0e-6
        if attr_name in BEAM_VALUES:
            return getattr(beam, attr_name)

        return 0.0

    def set_beam_attribute(self, name: str, attr_name: str, value: float):
        """Set `beam->attr` or `beam%sequence->attr`, as in MAD-X.

        Only this value changes. What follows from it, such as `pc` from `energy`, keeps
        its value until the next BEAM command, so that consumers cannot rely on them.
        """
        beam = self._referenced_beam(name)

        if attr_name == "freq0":  # MHz in MAD-X
            beam.freq0 = value * 1.0e6
        elif attr_name in BEAM_VALUES:
            setattr(beam, attr_name, value)
            if attr_name in ("mass", "energy", "pc", "gamma", "beta", "brho"):
                beam.energy_is_explicit = False

    def get_element_attribute(self, element_name: str, attr_name: str) -> Any:
        """Get an element's attribute value."""
        element_name = element_name.lower()
        attr_name = attr_name.lower()

        if element_name == "beam" or element_name.startswith("beam%"):
            return self.get_beam_attribute(element_name, attr_name)

        if element_name not in self.elements:
            self._warn(
                f"Unknown element '{element_name}', using 0.0 for "
                f"'{element_name}->{attr_name}'"
            )
            return 0.0

        element = self.elements[element_name]

        # Check if attribute has a deferred expression
        if attr_name in element.attribute_exprs:
            return self.evaluate(element.attribute_exprs[attr_name])

        if attr_name in element.attributes:
            return element.attributes[attr_name]

        self._warn(
            f"Element '{element_name}' has no attribute '{attr_name}', using 0.0"
        )
        return 0.0

    def set_option(self, name: str, value: Any):
        """Set a MAD-X OPTION value."""
        self.options[name.lower()] = value

    def get_option(self, name: str, default: Any = 0.0) -> Any:
        """Get a MAD-X OPTION value."""
        return self.options.get(name.lower(), default)

    def evaluate(self, expr: Expression) -> Any:
        """Evaluate an expression."""
        if isinstance(expr, NumberExpr):
            return expr.value

        if isinstance(expr, StringExpr):
            return expr.value

        if isinstance(expr, VariableExpr):
            return self.get_variable(expr.name)

        if isinstance(expr, AttributeExpr):
            return self.get_element_attribute(expr.element, expr.attribute)

        if isinstance(expr, UnaryExpr):
            val = self.evaluate(expr.operand)
            if expr.operator == "-":
                return -val
            return val

        if isinstance(expr, BinaryExpr):
            left = self.evaluate(expr.left)
            right = self.evaluate(expr.right)

            if expr.operator == "+":
                return left + right
            if expr.operator == "-":
                return left - right
            if expr.operator == "*":
                return left * right
            if expr.operator == "/":
                if right == 0:
                    self._warn("Division by zero, using 0.0")
                    return 0.0
                return left / right
            if expr.operator == "^":
                return _c_pow(left, right)

            raise self._error(f"Unknown operator: {expr.operator}")

        if isinstance(expr, FunctionExpr):
            name = expr.name.lower()

            # EXIST(var): returns 1 if variable is defined, 0 otherwise
            # Special case: checks name existence without evaluating
            if name == "exist":
                if len(expr.arguments) == 1 and isinstance(
                    expr.arguments[0], VariableExpr
                ):
                    return 1.0 if expr.arguments[0].name in self.variables else 0.0
                return 0.0

            # TABLE(): accesses MAD-X internal tables (TWISS, SURVEY, etc.)
            if name == "table":
                self._warn(
                    "TABLE() is not supported. "
                    "Use ImpactX diagnostics for beam moments; returning 0.0."
                )
                return 0.0

            if name not in MADXExpressionParser.FUNCTIONS:
                raise self._error(f"Unknown function: {name}")

            nargs, func = MADXExpressionParser.FUNCTIONS[name]
            if len(expr.arguments) != nargs:
                raise self._error(
                    f"Function {name} expects {nargs} arguments, "
                    f"got {len(expr.arguments)}"
                )

            args = [self.evaluate(arg) for arg in expr.arguments]
            try:
                return func(*args)
            except (ValueError, OverflowError) as error:
                result = _c_math_result(name, args, error)
                self._warn(f"{name}: {error}, using {result}")
                return result

        if isinstance(expr, ListExpr):
            return [self.evaluate(e) for e in expr.elements]

        raise self._error(f"Cannot evaluate expression type: {type(expr)}")


# =============================================================================
# Main Parser
# =============================================================================


class MADXParser:
    """
    MAD-X Parser.

    Parses MAD-X input files and builds a representation of the lattice.
    """

    def __init__(self):
        self.context = EvaluationContext()
        self.tokens: list[Token] = []
        self.pos = 0
        self._current_file = None
        self._root_dir: Optional[str] = None
        # The string attributes of MAD-X elements (`src/mad_dict.c`), which can be
        # unquoted, e.g. APERTYPE=ellipse.
        self._string_element_attributes = {
            "apertype",
            "type",
            "rbend_length",
            "comments",
            "from",
            "lfile",
            "tfile",
            "f3string",
        }

    def _current(self) -> Token:
        """Get current token."""
        if self.pos < len(self.tokens):
            return self.tokens[self.pos]
        return self.tokens[-1]

    def _peek(self, offset: int = 0) -> Token:
        """Look ahead at token."""
        pos = self.pos + offset
        if pos < len(self.tokens):
            return self.tokens[pos]
        return self.tokens[-1]

    def _advance(self) -> Token:
        """Advance and return current token."""
        token = self._current()
        if self.pos < len(self.tokens) - 1:
            self.pos += 1
        return token

    def _expect(self, *types: TokenType) -> Token:
        """Expect one of the given token types."""
        token = self._current()
        if token.type not in types:
            expected = " or ".join(t.name for t in types)
            raise self._error(
                f"Expected {expected}, got {token.type.name} ({token.value!r})",
            )
        return self._advance()

    def _token_file(self) -> Optional[str]:
        """File of the current token, e.g., of a macro body, else the current file."""
        if self.tokens and self._current().file:
            return self._current().file
        return self._current_file

    def _error(self, message: str) -> MADXInputError:
        """Create a MADXInputError with current file and line context."""
        line = self._current().line if self.tokens else None
        return MADXInputError(message, line_number=line, file=self._token_file())

    def _update_context_location(self):
        """Update file/line on the evaluation context for warning messages."""
        self.context.current_file = self._token_file()
        self.context.current_line = self._current().line if self.tokens else None

    def _warn(self, message: str):
        """Emit a warning with current file and line context."""
        file_info = self._token_file() or "<unknown>"
        line_info = self._current().line if self.tokens else "?"
        warnings.warn(f"{file_info}:{line_info}: {message}", MADXInputWarning)

    def _skip_semicolons(self):
        """Skip any semicolons."""
        while self._current().type == TokenType.SEMICOLON:
            self._advance()

    def parse(self, fn: str):
        """
        Parse a MAD-X file.

        Args:
            fn: Filename to parse
        """
        if not os.path.isfile(fn):
            raise FileNotFoundError(f"File '{fn}' not found!")

        self._current_file = fn
        self._root_dir = os.path.dirname(os.path.abspath(fn))

        with open(fn, "r") as f:
            text = f.read()

        self._parse_text(text)

    def parse_string(self, text: str):
        """Parse MAD-X input from a string."""
        self._current_file = "<string>"
        self._root_dir = None
        self._parse_text(text)

    def _parse_text(self, text: str):
        """Internal method to parse text."""
        lexer = MADXLexer(text, file=self._current_file)
        self.tokens = lexer.tokenize()
        self.pos = 0

        while self._current().type != TokenType.EOF:
            self._parse_statement()
            self._skip_semicolons()

    def _parse_statement(self):
        """Parse a single statement."""
        self._update_context_location()
        token = self._current()

        if token.type == TokenType.EOF:
            return

        if token.type == TokenType.SEMICOLON:
            self._advance()
            return

        if token.type != TokenType.IDENTIFIER:
            raise self._error(f"Expected identifier, got {token.type.name}")

        name = token.value.lower()

        # Check for label: definition
        if self._peek(1).type == TokenType.COLON:
            self._parse_labeled_definition()
            return

        # Check for macro definition: name(params): MACRO = { body };
        if self._peek(1).type == TokenType.LPAREN:
            # Scan ahead to see if this is name(...): MACRO
            scan = self.pos + 2
            depth = 1
            while scan < len(self.tokens) and depth > 0:
                if self.tokens[scan].type == TokenType.LPAREN:
                    depth += 1
                elif self.tokens[scan].type == TokenType.RPAREN:
                    depth -= 1
                scan += 1
            if scan < len(self.tokens) and self.tokens[scan].type == TokenType.COLON:
                self._parse_macro_definition()
                return

        # Check for variable assignment
        if self._peek(1).type in (TokenType.EQUALS, TokenType.COLON_EQUALS):
            self._parse_variable_assignment()
            return

        # Check for top-level element attribute updates:
        #   element_name, attr = expr, attr2 := expr2;
        # This form is common in machine model files for magnet strengths.
        if self._peek(1).type == TokenType.COMMA and name in self.context.elements:
            self._parse_element_attribute_update()
            return

        # Check for commands
        if self._peek(1).type == TokenType.ARROW and (
            name == "beam" or name.startswith("beam%")
        ):
            self._parse_beam_assignment()
            return

        if name == "beam":
            self._advance()  # skip 'beam'
            self._parse_beam_command()
            return

        if name == "resbeam":
            self._advance()  # skip 'resbeam'
            self._parse_resbeam_command()
            return

        if name == "use":
            self._parse_use_command()
            return

        if name == "option":
            self._parse_option_command()
            return

        if name == "const":
            self._parse_const_declaration()
            return

        if name == "real":
            self._advance()  # skip 'real'
            self._parse_variable_assignment()
            return

        if name == "int":
            self._advance()  # skip 'int'
            self._parse_variable_assignment(integer=True)
            return

        if name == "call":
            self._parse_call_command()
            return

        if name == "exec":
            self._parse_exec_command()
            return

        if name == "add2expr":
            self._parse_add2expr_command()
            return

        if name == "return":
            # RETURN stops reading the current file (used in CALL'd files)
            self._skip_until_semicolon()
            raise _ReturnStatement()

        if name == "system":
            self._warn("SYSTEM command is unsafe and not supported; skipping")
            self._skip_until_semicolon()
            return

        if name in ("seqedit", "endedit", "flatten", "install", "move", "remove"):
            self._warn(
                f"'{name.upper()}' sequence editing command is not supported. "
                "Please open a GitHub issue if you need it: "
                "https://github.com/BLAST-ImpactX/impactx/issues"
            )
            self._skip_until_semicolon()
            return

        if name in ("assign", "printf", "chdir"):
            self._warn(
                f"'{name.upper()}' I/O command is not supported; "
                "use ImpactX commands for I/O. Skipping."
            )
            self._skip_until_semicolon()
            return

        if name == "if":
            self._parse_if_statement()
            return

        if name == "while":
            self._parse_while_statement()
            return

        if name in (
            "title",
            "select",
            "twiss",
            "print",
            "value",
            "show",
            "help",
            "stop",
            "quit",
            "exit",
            "endsequence",
        ):
            # Skip these commands - just consume until semicolon
            self._skip_until_semicolon()
            return

        # Unknown statement - skip it with a warning
        self._warn(f"Skipping unknown statement starting with '{name}'")
        self._skip_until_semicolon()

    def _parse_element_attribute_update(self):
        """Parse top-level element attribute update statements.

        Example:
            mqxa.1r1, k1 := kqx.r1+ktqx1.r1, polarity=+1;
        """
        element_name = self._expect(TokenType.IDENTIFIER).value.lower()

        # If this element was not defined, consume statement and warn.
        elem = self.context.elements.get(element_name)
        if elem is None:
            self._warn(
                f"Element update references unknown element '{element_name}'; skipping"
            )
            self._skip_until_semicolon()
            return

        # Parse the attributes, with optional commas as in an element definition.
        while True:
            has_comma = self._current().type == TokenType.COMMA
            if has_comma:
                self._advance()
            if self._current().type != TokenType.IDENTIFIER or (
                not has_comma
                and self._peek(1).type not in (TokenType.EQUALS, TokenType.COLON_EQUALS)
            ):
                break

            attr_name = self._advance().value.lower()
            if self._current().type not in (TokenType.EQUALS, TokenType.COLON_EQUALS):
                # Boolean-style flag update
                elem.attributes[attr_name] = True
                elem.attribute_exprs.pop(attr_name, None)
                continue

            is_deferred = self._current().type == TokenType.COLON_EQUALS
            self._advance()

            if self._is_string_value(attr_name):
                elem.attributes[attr_name] = self._parse_string_value()
                elem.attribute_exprs.pop(attr_name, None)
            else:
                expr = self._parse_expression(attribute=True)
                if is_deferred:
                    elem.attribute_exprs[attr_name] = expr
                    elem.attributes[attr_name] = None
                else:
                    elem.attributes[attr_name] = self.context.evaluate(expr)
                    elem.attribute_exprs.pop(attr_name, None)

        self._expect(TokenType.SEMICOLON)

    def _parse_add2expr_command(self):
        """Parse ADD2EXPR command.

        MAD-X:
            ADD2EXPR, var=name, expr=<expression>;

        Appends an expression term to an existing deferred expression.
        """
        self._advance()  # skip 'add2expr'

        var_name = None
        add_expr = None

        while self._current().type == TokenType.COMMA:
            self._advance()  # skip comma
            if self._current().type != TokenType.IDENTIFIER:
                break

            attr_name = self._advance().value.lower()
            if self._current().type != TokenType.EQUALS:
                continue
            self._advance()

            if attr_name == "var":
                if self._current().type == TokenType.IDENTIFIER:
                    var_name = self._advance().value.lower()
                else:
                    expr = self._parse_expression(attribute=True)
                    var_name = str(self.context.evaluate(expr)).lower()
            elif attr_name == "expr":
                # Accept both expression syntax and quoted expression text.
                if self._current().type == TokenType.STRING:
                    expr_string = self._advance()
                    expr_tokens = MADXLexer(
                        expr_string.value,
                        file=expr_string.file,
                        line=expr_string.line,
                    ).tokenize()
                    # MAD-X reads "VAR := ... + EXPR;" as input (mad_cmd.c,
                    # exec_add_expression), so a semicolon can end EXPR
                    while (
                        len(expr_tokens) > 1
                        and expr_tokens[-2].type == TokenType.SEMICOLON
                    ):
                        del expr_tokens[-2]
                    add_expr = MADXExpressionParser(
                        expr_tokens, file=expr_string.file
                    ).parse_complete_expression()
                else:
                    add_expr = self._parse_expression(attribute=True)
            else:
                # Unknown attribute, consume expression and ignore.
                self._parse_expression(attribute=True)

        self._expect(TokenType.SEMICOLON)

        if not var_name or add_expr is None:
            self._warn("ADD2EXPR requires var= and expr= attributes; skipping")
            return

        # Compose onto existing expression/value.
        existing = self.context.variables.get(var_name)
        if existing is None:
            self.context.set_variable(var_name, expression=add_expr, deferred=True)
            self._warn(
                f"ADD2EXPR target '{var_name}' was undefined; initializing deferred expression from expr."
            )
            return

        if existing.deferred and existing.expression is not None:
            base_expr = existing.expression
        elif existing.value is not None:
            base_expr = NumberExpr(float(existing.value))
        else:
            base_expr = NumberExpr(0.0)

        combined = BinaryExpr("+", base_expr, add_expr)
        self.context.set_variable(var_name, expression=combined, deferred=True)

    def _skip_until_semicolon(self):
        """Skip tokens until semicolon or EOF."""
        while self._current().type not in (TokenType.SEMICOLON, TokenType.EOF):
            self._advance()
        if self._current().type == TokenType.SEMICOLON:
            self._advance()

    def _parse_if_condition(self) -> bool:
        """Parse a condition: ( logical_expr ).

        Supports compound conditions with && and ||, e.g.:
            IF ( a > 0 && b < 1 )
            IF ( x == 1 || y == 2 )

        MAD-X comparison operators (from mad_eval.c):
            ==, <>, <, >, <=, >=
        """
        self._expect(TokenType.LPAREN)
        result = self._parse_logical_or()
        self._expect(TokenType.RPAREN)
        return result

    def _skip_if_condition(self):
        """Skip a condition, ( logical_expr ), without evaluating it."""
        self._expect(TokenType.LPAREN)
        self._skip_condition()
        self._expect(TokenType.RPAREN)

    def _skip_condition(self, *stops: TokenType):
        """Skip condition tokens without evaluating them.

        Stops before a token of a type in ``stops`` outside of parentheses, or
        before the closing parenthesis of the condition.
        """
        depth = 0
        while self._current().type != TokenType.EOF:
            tok_type = self._current().type
            if tok_type == TokenType.RPAREN:
                if depth == 0:
                    return
                depth -= 1
            elif tok_type == TokenType.LPAREN:
                depth += 1
            elif depth == 0 and tok_type in stops:
                return
            self._advance()

    def _parse_logical_or(self) -> bool:
        """Parse logical OR: expr || expr || ..."""
        result = self._parse_logical_and()
        while self._current().type == TokenType.OR:
            self._advance()
            if result:
                # as in MAD-X, the right side of a decided || is not evaluated
                self._skip_condition(TokenType.OR)
            else:
                result = self._parse_logical_and()
        return result

    def _parse_logical_and(self) -> bool:
        """Parse logical AND: expr && expr && ..."""
        result = self._parse_comparison()
        while self._current().type == TokenType.AND:
            self._advance()
            if not result:
                # as in MAD-X, the right side of a decided && is not evaluated
                self._skip_condition(TokenType.AND, TokenType.OR)
            else:
                result = self._parse_comparison()
        return result

    def _parse_comparison(self) -> bool:
        """Parse a single comparison: arith_expr [op arith_expr]."""
        left_expr = self._parse_condition_operand()
        left_val = self.context.evaluate(left_expr)

        op = self._try_parse_comparison_op()
        if op is None:
            return bool(left_val)

        right_expr = self._parse_condition_operand()
        right_val = self.context.evaluate(right_expr)

        _cmp = {
            "==": lambda a, b: a == b,
            "<>": lambda a, b: a != b,
            "<": lambda a, b: a < b,
            ">": lambda a, b: a > b,
            "<=": lambda a, b: a <= b,
            ">=": lambda a, b: a >= b,
        }
        return _cmp[op](left_val, right_val)

    def _try_parse_comparison_op(self) -> Optional[str]:
        """Try to consume a comparison operator. Returns operator string or None."""
        tok = self._current()
        nt = self._peek(1)

        if tok.type == TokenType.EQUALS and nt.type == TokenType.EQUALS:
            self._advance()
            self._advance()
            return "=="
        if tok.type == TokenType.LT:
            if nt.type == TokenType.GT:
                self._advance()
                self._advance()
                return "<>"
            if nt.type == TokenType.EQUALS:
                self._advance()
                self._advance()
                return "<="
            self._advance()
            return "<"
        if tok.type == TokenType.GT:
            if nt.type == TokenType.EQUALS:
                self._advance()
                self._advance()
                return ">="
            self._advance()
            return ">"
        if tok.type == TokenType.EQUALS:
            raise self._error(
                "Use == for a comparison: MAD-X reads a condition with = as false"
            )
        return None

    def _parse_condition_operand(self) -> Expression:
        """Parse an arithmetic expression inside a condition.

        Stops at comparison operators, logical operators, or closing paren.
        """
        start = self.pos
        paren_depth = 0

        while self._current().type != TokenType.EOF:
            tok = self._current()
            if tok.type == TokenType.LPAREN:
                paren_depth += 1
            elif tok.type == TokenType.RPAREN:
                if paren_depth == 0:
                    break
                paren_depth -= 1
            elif paren_depth == 0:
                # Stop at logical operators
                if tok.type in (TokenType.AND, TokenType.OR):
                    break
                # Stop at comparison operators: ==, <>, <, <=, >, >=, and at =
                if tok.type in (TokenType.LT, TokenType.GT, TokenType.EQUALS):
                    break
            self.pos += 1

        end = self.pos
        self.pos = start

        expr = self._expression_parser(start, end).parse_complete_expression()
        self.pos = end
        return expr

    def _parse_if_statement(self):
        """Parse a MAD-X IF statement.

        Syntax:
            IF ( condition ) { statements; };
            IF ( condition ) { statements; } ELSEIF ( condition ) { statements; } ELSE { statements; };
        """
        self._advance()  # skip 'if'

        condition = self._parse_if_condition()
        self._execute_or_skip_brace_block(condition)

        # Handle ELSEIF / ELSE
        while (
            self._current().type == TokenType.IDENTIFIER
            and self._current().value == "elseif"
        ):
            self._advance()  # skip 'elseif'
            if condition:
                # as in MAD-X, a condition after a taken branch is not evaluated
                self._skip_if_condition()
                self._execute_or_skip_brace_block(False)
            else:
                condition = self._parse_if_condition()
                self._execute_or_skip_brace_block(condition)

        # Handle ELSE
        if (
            self._current().type == TokenType.IDENTIFIER
            and self._current().value == "else"
        ):
            self._advance()  # skip 'else'
            self._execute_or_skip_brace_block(not condition)

    def _execute_or_skip_brace_block(self, execute: bool):
        """Execute or skip a { ... } block, then consume trailing semicolon."""
        self._expect(TokenType.LBRACE)
        if execute:
            while self._current().type not in (TokenType.RBRACE, TokenType.EOF):
                self._parse_statement()
                self._skip_semicolons()
        else:
            depth = 1
            while depth > 0 and self._current().type != TokenType.EOF:
                if self._current().type == TokenType.LBRACE:
                    depth += 1
                elif self._current().type == TokenType.RBRACE:
                    depth -= 1
                    if depth == 0:
                        break
                self._advance()
        self._expect(TokenType.RBRACE)
        if self._current().type == TokenType.SEMICOLON:
            self._advance()

    def _parse_while_statement(self):
        """Parse a MAD-X WHILE statement.

        Syntax:
            WHILE ( condition ) { statements; }
        """
        self._advance()  # skip 'while'

        # Save token position before the condition so we can loop back
        max_iterations = 100000  # safety limit
        loop_start = self.pos

        for _ in range(max_iterations):
            self.pos = loop_start
            condition = self._parse_if_condition()

            if not condition:
                self._execute_or_skip_brace_block(False)
                break

            self._execute_or_skip_brace_block(True)
        else:
            raise self._error(f"WHILE loop exceeded {max_iterations} iterations")

    def _parse_macro_definition(self):
        """Parse a macro definition: name(params): MACRO = { body };"""
        macro_name = self._advance().value  # name
        self._expect(TokenType.LPAREN)

        # Parse parameter names
        params = []
        if self._current().type == TokenType.IDENTIFIER:
            params.append(self._advance().value)
            while self._current().type == TokenType.COMMA:
                self._advance()
                params.append(self._expect(TokenType.IDENTIFIER).value)
        self._expect(TokenType.RPAREN)
        self._expect(TokenType.COLON)

        keyword = self._expect(TokenType.IDENTIFIER).value.lower()
        if keyword != "macro":
            raise self._error(f"Expected MACRO, got '{keyword}'")

        self._expect(TokenType.EQUALS)
        self._expect(TokenType.LBRACE)

        # Capture body text between { and }
        body_tokens = []
        depth = 1
        while depth > 0 and self._current().type != TokenType.EOF:
            if self._current().type == TokenType.LBRACE:
                depth += 1
            elif self._current().type == TokenType.RBRACE:
                depth -= 1
                if depth == 0:
                    break
            body_tokens.append(self._current())
            self._advance()

        self._expect(TokenType.RBRACE)
        self._expect(TokenType.SEMICOLON)

        # Store the macro: params and body tokens
        self.context.macros[macro_name] = (params, body_tokens)

    def _parse_exec_command(self):
        """Parse EXEC, MacroName($arg1, $arg2, ...);

        Substitutes $argN with the corresponding variable value,
        then parses the expanded macro body.
        """
        self._advance()  # skip 'exec'
        self._expect(TokenType.COMMA)

        macro_name = self._expect(TokenType.IDENTIFIER).value

        # Parse arguments
        args = []
        if self._current().type == TokenType.LPAREN:
            self._advance()
            if self._current().type != TokenType.RPAREN:
                # $var references - the $ is part of the identifier
                args.append(self._expect(TokenType.IDENTIFIER).value)
                while self._current().type == TokenType.COMMA:
                    self._advance()
                    args.append(self._expect(TokenType.IDENTIFIER).value)
            self._expect(TokenType.RPAREN)

        self._expect(TokenType.SEMICOLON)

        if macro_name not in self.context.macros:
            self._warn(f"Unknown macro '{macro_name}', skipping EXEC")
            return

        params, body_tokens = self.context.macros[macro_name]

        # Build substitution map: param_name -> arg identifier string
        # MAD-X macros do textual substitution: the argument name replaces
        # the formal parameter wherever it appears in the body tokens.
        subs = {}
        for i, param in enumerate(params):
            if i < len(args):
                # Strip leading $ from argument name
                subs[param] = args[i].lstrip("$")

        # Substitute parameter references in body tokens
        expanded = []
        for tok in body_tokens:
            if tok.type == TokenType.IDENTIFIER and tok.value in subs:
                replacement = subs[tok.value]
                # Textual substitution: replace with an identifier token
                # (the identifier will be resolved as a variable, element
                # name, or line reference during normal parsing)
                expanded.append(
                    Token(
                        TokenType.IDENTIFIER,
                        replacement,
                        tok.line,
                        tok.column,
                        tok.file,
                    )
                )
            else:
                expanded.append(tok)

        # Parse the expanded body
        last = expanded[-1] if expanded else self._current()
        expanded.append(Token(TokenType.EOF, None, last.line, last.column, last.file))
        saved_tokens = self.tokens
        saved_pos = self.pos
        self.tokens = expanded
        self.pos = 0

        while self._current().type != TokenType.EOF:
            self._parse_statement()
            self._skip_semicolons()

        self.tokens = saved_tokens
        self.pos = saved_pos

    def _parse_labeled_definition(self):
        """Parse a labeled definition (element or line) or a labeled beam command."""
        name = self._advance().value  # identifier
        self._expect(TokenType.COLON)  # :

        if name.lower() in ("beam", "resbeam"):
            self.context._warn("statement label is protected keyword, skipped")
            self._skip_until_semicolon()
            return

        # Get the type/keyword
        keyword = self._expect(TokenType.IDENTIFIER).value.lower()

        if keyword == "line":
            self._parse_line_definition(name)
        elif keyword == "sequence":
            self._parse_sequence_definition(name)
        elif keyword == "beam":
            self._parse_beam_command()
        elif keyword == "resbeam":
            self._parse_resbeam_command()
        else:
            self._parse_element_definition(name, keyword)

    def _parse_element_definition(self, name: str, element_type: str):
        """Parse an element definition."""
        attributes = {}
        attribute_exprs = {}

        # Check if element_type is actually a reference to a previously defined element
        # (element inheritance in MAD-X, e.g., "fmagu01: fmag;")
        parent = self.context.elements.get(element_type)
        if parent is not None:
            # Inherit type and attributes from parent element
            element_type = parent.type
            attributes.update(parent.attributes)
            attribute_exprs.update(parent.attribute_exprs)

        # Parse attributes. As in MAD-X, a comma is optional before an attribute with a
        # value, but a number or an expression runs to the next comma.
        while True:
            has_comma = False
            if self._current().type == TokenType.COMMA:
                self._advance()  # ,
                has_comma = True

            if self._current().type != TokenType.IDENTIFIER:
                break

            # Without a comma, only continue if the identifier is followed
            # by = or := (otherwise it's the start of a new statement)
            if not has_comma and self._peek(1).type not in (
                TokenType.EQUALS,
                TokenType.COLON_EQUALS,
            ):
                break

            attr_name = self._advance().value.lower()

            # Check for = or :=
            if self._current().type == TokenType.COLON_EQUALS:
                self._advance()
                expr = self._parse_expression(attribute=True)
                attribute_exprs[attr_name] = expr
                # := means deferred evaluation; don't evaluate now
                attributes[attr_name] = None
            elif self._current().type == TokenType.EQUALS:
                self._advance()
                if self._is_string_value(attr_name):
                    attributes[attr_name] = self._parse_string_value()
                else:
                    expr = self._parse_expression(attribute=True)
                    attributes[attr_name] = self.context.evaluate(expr)
            else:
                # Boolean flag
                attributes[attr_name] = True

        self._expect(TokenType.SEMICOLON)

        # Store the element
        element = Element(name, element_type, attributes, attribute_exprs)
        self.context.elements[name] = element

    def _parse_line_definition(self, name: str):
        """Parse a LINE definition."""
        self._expect(TokenType.EQUALS)
        self._expect(TokenType.LPAREN)

        elements = self._parse_line_elements()

        self._expect(TokenType.RPAREN)
        self._expect(TokenType.SEMICOLON)

        line = Line(name, elements)
        self.context.lines[name] = line

    def _get_element_length(self, elem_name: str) -> float:
        """Get an element's length, evaluating deferred expressions if needed."""
        elem = self.context.elements.get(elem_name)
        if elem is None:
            return 0.0
        if "l" in elem.attribute_exprs:
            return self.context.evaluate(elem.attribute_exprs["l"])
        if "l" in elem.attributes and elem.attributes["l"] is not None:
            return elem.attributes["l"]
        return 0.0

    def _parse_sequence_definition(self, name: str):
        """Parse a SEQUENCE definition.

        Syntax:
            name: SEQUENCE, L=length, REFER=centre;
              elem1: type, at=pos;   ! labeled placement
              elem2, at=pos;         ! unlabeled placement (existing element)
            ENDSEQUENCE;

        The REFER attribute controls how 'at' positions are interpreted:
            centre (default) - 'at' is the element center
            entry            - 'at' is the element entry point
            exit             - 'at' is the element exit point

        Elements are collected, positions adjusted for REFER, sorted,
        and stored as a Line for compatibility with getBeamline().
        """
        # Parse sequence-level attributes (L=..., REFER=..., etc.)
        refer = "centre"  # MAD-X default
        length = None

        while self._current().type == TokenType.COMMA:
            self._advance()
            if self._current().type != TokenType.IDENTIFIER:
                break
            attr_name = self._advance().value.lower()
            if self._current().type in (TokenType.EQUALS, TokenType.COLON_EQUALS):
                self._advance()
                if attr_name == "refer":
                    # REFER value is an identifier: centre, entry, or exit
                    if self._current().type == TokenType.IDENTIFIER:
                        refer = self._advance().value.lower()
                    else:  # consume unexpected form
                        self._parse_expression(attribute=True)
                elif attr_name == "l":
                    length = self.context.evaluate(
                        self._parse_expression(attribute=True)
                    )
                else:
                    self._parse_expression(attribute=True)  # consume but discard
            # else: boolean flag, ignore

        # MAD-X places elements by their entry or exit only for ENTRY and EXIT, else
        # by their centre (mad_seq.c, enter_sequence), e.g., for the spelling CENTER.
        # Any other value is likely a typo that would shift every element: an error.
        if refer == "center":
            refer = "centre"
        if refer not in ("centre", "entry", "exit"):
            raise self._error(
                f"SEQUENCE '{name}': unknown REFER={refer}, use CENTRE, ENTRY or EXIT "
                "(MAD-X would place the elements by their centre)."
            )

        self._expect(TokenType.SEMICOLON)

        # Parse sequence entries until ENDSEQUENCE
        # Each entry: (at_position, element_name, from_element_or_None)
        seq_entries = []

        while self._current().type != TokenType.EOF:
            token = self._current()

            if token.type == TokenType.SEMICOLON:
                self._advance()
                continue

            if token.type != TokenType.IDENTIFIER:
                break

            entry_name = token.value.lower()

            # Check for ENDSEQUENCE
            if entry_name == "endsequence":
                self._advance()
                self._expect(TokenType.SEMICOLON)
                break

            # Two forms:
            #   1) labeled:   entry_name : type, at=pos, from=ref;
            #   2) unlabeled: entry_name, at=pos, from=ref;
            if self._peek(1).type == TokenType.COLON:
                # Labeled: parse as element definition first, then extract 'at'/'from'
                self._parse_labeled_definition()
                elem = self.context.elements.get(entry_name)
                at_pos = 0.0
                from_elem = None
                if elem:
                    if "at" in elem.attributes and elem.attributes["at"] is not None:
                        at_pos = elem.attributes["at"]
                    from_val = elem.attributes.get("from")
                    if isinstance(from_val, str):
                        from_elem = from_val
                seq_entries.append((at_pos, entry_name, from_elem))
            else:
                # Unlabeled: element_name, at = expr, from = name ;
                self._advance()  # consume element name
                at_pos = 0.0
                from_elem = None
                while self._current().type == TokenType.COMMA:
                    self._advance()
                    if self._current().type != TokenType.IDENTIFIER:
                        break
                    attr_name = self._advance().value.lower()
                    if self._current().type in (
                        TokenType.EQUALS,
                        TokenType.COLON_EQUALS,
                    ):
                        self._advance()
                        if attr_name == "from":
                            # FROM value is an element name (identifier)
                            if self._current().type == TokenType.IDENTIFIER:
                                from_elem = self._advance().value
                            else:
                                self._parse_expression(attribute=True)  # consume
                        else:
                            expr = self._parse_expression(attribute=True)
                            if attr_name == "at":
                                at_pos = self.context.evaluate(expr)
                self._expect(TokenType.SEMICOLON)
                seq_entries.append((at_pos, entry_name, from_elem))

        # Resolve FROM references: position is relative to the named element
        if any(f is not None for _, _, f in seq_entries):
            # Build map of element name -> absolute position (for entries without FROM)
            abs_positions = {}
            for at_pos, elem_name, from_elem in seq_entries:
                if from_elem is None:
                    abs_positions[elem_name] = at_pos

            resolved = []
            for at_pos, elem_name, from_elem in seq_entries:
                if from_elem is not None and from_elem in abs_positions:
                    resolved.append((at_pos + abs_positions[from_elem], elem_name))
                else:
                    resolved.append((at_pos, elem_name))
            seq_entries = [(a, n, None) for a, n in resolved]

        # Adjust positions based on REFER and sort
        if refer != "centre":
            adjusted = []
            for at_pos, elem_name, _ in seq_entries:
                elem_len = self._get_element_length(elem_name)
                if refer == "entry":
                    # 'at' marks the entry; center is at + L/2
                    adjusted.append((at_pos + elem_len / 2.0, elem_name, None))
                elif refer == "exit":
                    # 'at' marks the exit; center is at - L/2
                    adjusted.append((at_pos - elem_len / 2.0, elem_name, None))
            seq_entries = adjusted

        seq_entries.sort(key=lambda x: x[0])

        # Insert drifts between elements to fill gaps
        elements = []
        cursor = 0.0  # tracks the end of the last element

        for center_pos, elem_name, _ in seq_entries:
            elem_len = self._get_element_length(elem_name)
            entry_pos = center_pos - elem_len / 2.0

            gap = entry_pos - cursor
            if gap > 1e-15:
                drift_name = f"_drift_{name}_{len(elements)}"
                self.context.elements[drift_name] = Element(
                    drift_name, "drift", {"l": gap}
                )
                elements.append(
                    {"name": drift_name, "multiplier": 1, "reversed": False}
                )
            elif gap < -1e-10:
                self._warn(
                    f"SEQUENCE '{name}': elements overlap by {-gap:.6g} m "
                    f"at '{elem_name}' (pos={center_pos})"
                )

            elements.append({"name": elem_name, "multiplier": 1, "reversed": False})
            cursor = center_pos + elem_len / 2.0

        # MAD-X ends a sequence at its length L, with a drift from the last element
        # (mad_seq.c: the $end marker at L in enter_sequence, and add_drifts)
        if length is not None:
            gap = length - cursor
            if gap > 1e-15:
                drift_name = f"_drift_{name}_{len(elements)}"
                self.context.elements[drift_name] = Element(
                    drift_name, "drift", {"l": gap}
                )
                elements.append(
                    {"name": drift_name, "multiplier": 1, "reversed": False}
                )
            elif gap < -1e-10:
                self._warn(
                    f"SEQUENCE '{name}': elements extend {-gap:.6g} m beyond its "
                    f"length L={length}"
                )

        line = Line(name, elements)
        self.context.lines[name] = line

    def _parse_line_elements(self) -> list:
        """Parse the elements inside a LINE definition."""
        elements = []

        while True:
            elem = self._parse_line_element()
            if elem is not None:
                elements.append(elem)

            if self._current().type == TokenType.COMMA:
                self._advance()  # ,
            elif self._current().type in (
                TokenType.IDENTIFIER,
                TokenType.NUMBER,
                TokenType.MINUS,
                TokenType.LPAREN,
            ):
                # Missing comma — tolerate it (common in real MAD-X files)
                pass
            else:
                break

        return elements

    def _parse_line_element(self):
        """Parse a single line element (possibly with multiplier or reversal)."""
        # Check for reversal operator (-)
        reversed_flag = False
        if self._current().type == TokenType.MINUS:
            self._advance()
            reversed_flag = True

        # Check for multiplier: n * element or (n * subline)
        multiplier = 1

        # Check for parenthesized group with potential multiplier
        if self._current().type == TokenType.LPAREN:
            # Could be (n * element) or just (elements)
            self._advance()

            # Check if first thing is a number followed by *
            if (
                self._current().type == TokenType.NUMBER
                and self._peek(1).type == TokenType.STAR
            ):
                multiplier = int(self._advance().value)
                self._expect(TokenType.STAR)

            # Now parse the inner elements
            inner_elements = self._parse_line_elements()
            self._expect(TokenType.RPAREN)

            return {
                "multiplier": multiplier,
                "elements": inner_elements,
                "reversed": reversed_flag,
            }

        # Check for number * element or number * (group)
        has_multiplier = False
        if self._current().type == TokenType.NUMBER:
            num = self._advance().value
            if self._current().type == TokenType.STAR:
                self._advance()
                multiplier = int(num)
                has_multiplier = True
            else:
                # Shouldn't happen in valid MAD-X
                raise self._error("Expected * after number in LINE")

        # Parenthesized group after multiplier: n * (elements)
        if has_multiplier and self._current().type == TokenType.LPAREN:
            self._advance()
            inner_elements = self._parse_line_elements()
            self._expect(TokenType.RPAREN)
            return {
                "multiplier": multiplier,
                "elements": inner_elements,
                "reversed": reversed_flag,
            }

        # Now we should have an identifier
        if self._current().type == TokenType.IDENTIFIER:
            name = self._advance().value

            # Check for identifier used as multiplier: varname * element_or_group
            if self._current().type == TokenType.STAR:
                self._advance()
                multiplier = int(self.context.get_variable(name))

                # Parenthesized group: var * (elements)
                if self._current().type == TokenType.LPAREN:
                    self._advance()
                    inner_elements = self._parse_line_elements()
                    self._expect(TokenType.RPAREN)
                    return {
                        "multiplier": multiplier,
                        "elements": inner_elements,
                        "reversed": reversed_flag,
                    }

                # Single element: var * element
                if self._current().type == TokenType.IDENTIFIER:
                    elem_name = self._advance().value
                    return {
                        "name": elem_name,
                        "multiplier": multiplier,
                        "reversed": reversed_flag,
                    }

            return {
                "name": name,
                "multiplier": multiplier,
                "reversed": reversed_flag,
            }

        return None

    def _expression_parser(self, start: int, end: int) -> MADXExpressionParser:
        """Create an expression parser for the tokens in [start, end).

        Its end of input has the line and file of the last token of the range,
        or of the token at ``end`` for an empty range.
        """
        last = self.tokens[end - 1] if end > start else self.tokens[end]
        eof = Token(TokenType.EOF, None, last.line, last.column, last.file)
        return MADXExpressionParser(
            self.tokens[start:end] + [eof], file=last.file or self._current_file
        )

    def _parse_expression(
        self, *, attribute: bool = False, negated_flags: bool = False
    ) -> Expression:
        """Parse a value up to the next comma or semicolon.

        :param attribute: the value of a command or element attribute. As in MAD-X
            (mad_cmdpar.c, decode_par), TRUE, FALSE and a {...} array end there, so
            that the next attribute can follow without a comma.
        :param negated_flags: a minus followed by a flag can start the next
            parameter, as in OPTION, RBARC=FALSE -WARN.
        """
        # Do not split an arithmetic expression such as FALSE+1 or TRUE-S.
        first = self._current()
        if (
            attribute
            and first.type == TokenType.IDENTIFIER
            and first.value in ("true", "false")
        ):
            following = self._peek(1).type
            if following == TokenType.IDENTIFIER or (
                negated_flags
                and following == TokenType.MINUS
                and self._peek(2).type == TokenType.IDENTIFIER
            ):
                return VariableExpr(self._advance().value)

        # Find the extent of the expression (until comma, semicolon, or rparen at depth 0)
        start = self.pos
        array = attribute and self._current().type == TokenType.LBRACE
        paren_depth = 0
        brace_depth = 0

        while self._current().type != TokenType.EOF:
            if self._current().type == TokenType.LPAREN:
                paren_depth += 1
            elif self._current().type == TokenType.RPAREN:
                if paren_depth == 0:
                    break
                paren_depth -= 1
            elif self._current().type == TokenType.LBRACE:
                brace_depth += 1
            elif self._current().type == TokenType.RBRACE:
                if brace_depth == 0:
                    break  # the end of an IF or WHILE block
                brace_depth -= 1
                if array and brace_depth == 0:
                    self.pos += 1
                    break
            elif (
                self._current().type in (TokenType.COMMA, TokenType.SEMICOLON)
                and paren_depth == 0
                and brace_depth == 0
            ):
                break
            self.pos += 1

        end = self.pos
        hint = "missing comma or operator?" if attribute else "missing operator?"
        expr = self._expression_parser(start, end).parse_complete_expression(hint)
        self.pos = end
        return expr

    def _is_string_value(self, attr_name: str) -> bool:
        """Whether the value of an element attribute is a string."""
        return (
            attr_name in self._string_element_attributes
            and self._current().type
            in (
                TokenType.IDENTIFIER,
                TokenType.STRING,
                TokenType.NUMBER,
            )
        )

    def _parse_string_value(self) -> str:
        """Parse the value of a string attribute, as in MAD-X: quoted, or lowercase
        text up to a space, comma or semicolon, e.g., ``TYPE=MB-2A``."""
        token = self._advance()
        if token.type == TokenType.STRING:
            return token.value
        text = token.spelling
        while (
            self._current().type
            not in (
                TokenType.COMMA,
                TokenType.SEMICOLON,
                TokenType.RBRACE,
                TokenType.EOF,
            )
            and self._current().line == token.line
            and self._current().column == token.column + len(token.spelling)
        ):
            token = self._advance()
            text += token.spelling
        return text.lower()

    def _parse_variable_assignment(self, integer: bool = False):
        """Parse a variable assignment."""
        name = self._expect(TokenType.IDENTIFIER).value

        deferred = False
        if self._current().type == TokenType.COLON_EQUALS:
            self._advance()
            deferred = True
        else:
            self._expect(TokenType.EQUALS)

        expr = self._parse_expression()
        self._expect(TokenType.SEMICOLON)

        if integer and not deferred:
            value = int(self.context.evaluate(expr))
            self.context.set_variable(
                name, value=value, expression=expr, deferred=False
            )
        else:
            self.context.set_variable(name, expression=expr, deferred=deferred)

    def _parse_const_declaration(self):
        """Parse a CONST declaration."""
        self._advance()  # skip 'const'

        # Optional 'real' or 'int'
        integer = False
        if self._current().type == TokenType.IDENTIFIER:
            if self._current().value == "int":
                integer = True
                self._advance()
            elif self._current().value == "real":
                self._advance()

        name = self._expect(TokenType.IDENTIFIER).value

        deferred = False
        if self._current().type == TokenType.COLON_EQUALS:
            self._advance()
            deferred = True
        else:
            self._expect(TokenType.EQUALS)

        expr = self._parse_expression()
        self._expect(TokenType.SEMICOLON)

        if deferred:
            self.context.set_variable(
                name, expression=expr, deferred=True, constant=True
            )
        else:
            value = self.context.evaluate(expr)
            if integer:
                value = int(value)
            self.context.set_variable(
                name, value=value, expression=expr, deferred=False, constant=True
            )

    def _parse_beam_parameters(
        self, allowed: tuple = BEAM_PARAMETERS
    ) -> tuple[Optional[str], dict, Optional[str]]:
        """Parse the parameters of a beam command through its semicolon, as in MAD-X.

        A comma is optional except after a numeric value. A parameter without a value
        takes its default in `src/mad_dict.c`: a flag is set, or cleared by `-NAME`, a
        number is zero, and PARTICLE is a positron. An unknown parameter raises, also
        where MAD-X makes it part of a preceding string value, which turns a typo in
        `PARTICLE=PROTON, ENERGIE=3` into an unknown particle with the electron mass.

        :param allowed: the parameters of the command
        :return: the particle name, the unevaluated values, and the sequence name
        """
        particle = None
        exprs = {}
        sequence_name = None

        while self._current().type not in (TokenType.SEMICOLON, TokenType.EOF):
            if self._current().type == TokenType.COMMA:
                self._advance()
                continue
            negated = self._current().type == TokenType.MINUS
            if negated:
                self._advance()

            attr_name = self._expect(TokenType.IDENTIFIER).value.lower()
            if attr_name not in allowed:
                raise self.context._error(f"Illegal keyword: {attr_name}")

            if self._current().type not in (TokenType.EQUALS, TokenType.COLON_EQUALS):
                if attr_name == "particle":
                    particle = "positron"
                elif attr_name in ("bunched", "radiate"):
                    exprs[attr_name] = NumberExpr(0.0 if negated else 1.0)
                elif attr_name not in ("sequence", "pdamp"):
                    exprs[attr_name] = NumberExpr(0.0)
                continue
            self._advance()

            if attr_name == "particle":
                particle = self._parse_beam_name()
            elif attr_name == "sequence":
                sequence_name = self._parse_beam_name()
            else:
                exprs[attr_name] = self._parse_expression(
                    attribute=True, negated_flags=attr_name in ("bunched", "radiate")
                )

        self._expect(TokenType.SEMICOLON)

        return particle, exprs, sequence_name

    def _parse_beam_name(self) -> str:
        """Parse a name in a beam command, as in MAD-X.

        A quoted name keeps its case. Otherwise, signs and numbers continue the name,
        as in `H-` or `PB208+82`, except for a sign before another parameter, as in
        `PROTON -RADIATE`.
        """
        token = self._expect(TokenType.STRING, TokenType.IDENTIFIER)
        name = token.value
        if token.type == TokenType.STRING:
            return name

        while self._current().type in (
            TokenType.MINUS,
            TokenType.PLUS,
            TokenType.NUMBER,
        ):
            token = self._current()
            if (
                token.type != TokenType.NUMBER
                and self._peek(1).type == TokenType.IDENTIFIER
            ):
                break
            self._advance()
            name += (
                f"{token.value:g}" if token.type == TokenType.NUMBER else token.value
            )

        return name

    def _parse_beam_value(self, attr: str, expr: Expression) -> float:
        """Evaluate a value of a BEAM command, of which only the used ones are read."""
        try:
            return float(self.context.evaluate(expr))
        except (TypeError, ValueError) as error:
            raise self.context._error(f"BEAM {attr.upper()}: {error}") from error

    def _parse_resbeam_command(self):
        """Parse a RESBEAM command, after its name, which restores the beam defaults."""
        _, _, sequence_name = self._parse_beam_parameters(allowed=("sequence",))
        self.context.beams[sequence_name] = Beam(defined=True)

    def _parse_beam_assignment(self):
        """Parse `beam->name = value` or `beam%sequence->name = value`.

        As in MAD-X, also `:=` evaluates the value now.
        """
        beam_name = self._advance().value
        self._expect(TokenType.ARROW)
        attr_name = self._expect(TokenType.IDENTIFIER).value.lower()
        self._expect(TokenType.EQUALS, TokenType.COLON_EQUALS)
        expr = self._parse_expression()
        self._expect(TokenType.SEMICOLON)

        value = self._parse_beam_value(attr_name, expr)
        self.context.set_beam_attribute(beam_name, attr_name, value)

    def _parse_beam_command(self):
        """Parse a BEAM command, after its name, and apply it as MAD-X `update_beam`.

        MAD-X allows multiple BEAM commands for different sequences via
        BEAM, SEQUENCE=name, ...;  The beam is stored per-sequence.
        A BEAM without SEQUENCE= updates the default beam.
        The energy comes from the first of ENERGY, PC, GAMMA, BETA, BRHO.

        The values of the command are computed on a copy, which replaces the beam at the
        end: as in MAD-X, `beam->name` in the command reads the beam before the command.
        A new beam starts from the MAD-X defaults.
        """
        particle, exprs, sequence_name = self._parse_beam_parameters()

        previous = self.context.beams.get(sequence_name)
        beam = copy.copy(previous) if previous is not None else Beam()
        beam.defined = True

        beam.particle, beam.mass, beam.charge = self._resolve_beam_particle(
            beam, particle, exprs
        )

        energy_params = [
            attr for attr in ("energy", "pc", "gamma", "beta", "brho") if attr in exprs
        ]
        if energy_params:
            attr, *ignored = energy_params
            if ignored:
                self.context._warn(
                    f"BEAM sets the energy from {attr.upper()}; "
                    f"ignoring {', '.join(a.upper() for a in ignored)}"
                )
            value = self._parse_beam_value(attr, exprs[attr])
            self._check_beam_energy(attr, value, beam.mass)
            beam.set_energy(attr, value)
            beam.energy_is_explicit = True
        else:
            self._check_beam_energy("energy", beam.energy, beam.mass)
            beam.set_energy("energy", beam.energy)

        self._apply_beam_parameters(beam, exprs)

        self.context.beams[sequence_name] = beam

    def _apply_beam_parameters(self, beam: Beam, exprs: dict):
        """Apply the parameters of a BEAM command that follow from its energy."""

        def value(attr: str) -> float:
            return self._parse_beam_value(attr, exprs[attr])

        beta_gamma = beam.beta * beam.gamma
        for emittance, normalized in (("ex", "exn"), ("ey", "eyn")):
            if emittance in exprs:
                setattr(beam, emittance, value(emittance))
                setattr(beam, normalized, getattr(beam, emittance) * beta_gamma)
            elif normalized in exprs:
                setattr(beam, normalized, value(normalized))
                setattr(
                    beam, emittance, _c_divide(getattr(beam, normalized), beta_gamma)
                )

        # MAD-X BEAM/FREQ0 is stored internally in MHz, not Hz --
        # the upstream user guide (Introduction/beam.html) is stale
        # on this point. Source-code evidence: mad_beam.c:278 uses
        # freq0 = beta*c/(1e6*circ), and mad_beam.c:366 uses
        # freq0 = (beta*c*1e-6)/circ. We normalize to Hz here so
        # downstream ImpactX consumers work in SI units.
        freq0_MHz = 0.0
        if "circ" in exprs:
            beam.circ = value("circ")
            if beam.circ > 0.0:
                freq0_MHz = beam.beta * CLIGHT * 1.0e-6 / beam.circ
            beam.freq0 = freq0_MHz * 1.0e6
        elif "freq0" in exprs:
            freq0_MHz = value("freq0")
            beam.circ = 0.0
            if freq0_MHz > 0.0:
                beam.circ = beam.beta * CLIGHT * 1.0e-6 / freq0_MHz
            beam.freq0 = freq0_MHz * 1.0e6

        amperes_per_particle = beam.beta * freq0_MHz * 1.0e6 * QELECT
        beam.bcurrent = value("bcurrent") if "bcurrent" in exprs else 0.0
        if beam.bcurrent > 0.0 and freq0_MHz > 0.0:
            beam.npart = _c_divide(beam.bcurrent, amperes_per_particle)
        elif "npart" in exprs:
            beam.npart = value("npart")
            beam.bcurrent = beam.npart * amperes_per_particle

        for attr in ("et", "sigt", "sige", "kbunch", "bv", "bunched", "radiate"):
            if attr in exprs:
                setattr(beam, attr, value(attr))

    def _resolve_beam_particle(
        self, beam: Beam, particle: Optional[str], exprs: dict
    ) -> tuple[str, float, float]:
        """Particle name, rest energy [GeV] and charge [e] after a BEAM command."""
        mass = charge = 0.0

        if particle is not None:
            name = particle
            if name in self.context.PARTICLES:
                mass, charge = self.context.PARTICLES[name]
            else:
                # Stricter than MAD-X, which gives any unknown name the electron mass
                # with a warning, so that a typo would turn into an electron.
                if "mass" not in exprs:
                    known = ", ".join(self.context.PARTICLES)
                    raise self.context._error(
                        f"BEAM particle '{name}' is unknown and has no MASS. Known "
                        f"particles are {known}, and a quoted name is case-sensitive."
                    )
                mass = self._parse_beam_value("mass", exprs["mass"])
                if "charge" in exprs:
                    charge = self._parse_beam_value("charge", exprs["charge"])
                else:
                    self.context._warn(f"charge +1 given to unknown particle: {name}")
                    charge = 1.0
        elif "mass" in exprs:
            name = "default"
            mass = self._parse_beam_value("mass", exprs["mass"])
            if "charge" in exprs:
                charge = self._parse_beam_value("charge", exprs["charge"])
            else:
                self.context._warn(f"charge +1 given to user particle: {name}")
                charge = 1.0
        else:
            name = beam.particle

        if name == "ion":
            if "mass" in exprs:
                mass = self._parse_beam_value("mass", exprs["mass"])
            if "charge" in exprs:
                charge = self._parse_beam_value("charge", exprs["charge"])
            else:
                charge = beam.charge

        # a value of zero keeps the one of the beam
        return name, mass or beam.mass, charge or beam.charge

    def _check_beam_energy(self, attr: str, value: float, mass: float):
        """Stop on an energy parameter where MAD-X stops."""
        if attr == "energy" and value <= mass:
            raise self.context._error(
                f"BEAM energy {value} GeV must exceed the mass {mass} GeV"
            )
        if attr == "pc" and value <= 0.0:
            raise self.context._error("BEAM PC must be > 0")
        if attr == "gamma" and value <= 1.0:
            raise self.context._error("BEAM GAMMA must be > 1")
        if attr == "beta" and value >= 1.0:
            raise self.context._error("BEAM BETA must be < 1")
        if attr == "brho" and value < 0.0:
            raise self.context._error("BEAM BRHO must be >= 0")

    def _parse_use_command(self):
        """Parse the USE command."""
        self._advance()  # skip 'use'

        while self._current().type == TokenType.COMMA:
            self._advance()

            if self._current().type != TokenType.IDENTIFIER:
                break

            attr_name = self._advance().value.lower()

            if attr_name in ("sequence", "period"):
                self._expect(TokenType.EQUALS)
                if self._current().type in (TokenType.IDENTIFIER, TokenType.STRING):
                    # a quoted name keeps its case, and MAD-X skips an unknown one
                    name = self._advance().value
                    if name in self.context.lines:
                        self.context.selected_sequence = name
                        self.context.unknown_use_error = None
                    else:
                        self.context._warn(f"unknown sequence skipped: {name}")
                        self.context.unknown_use_error = self.context._error(
                            f"USE: sequence '{name}' is not defined"
                        )
            else:
                if self._current().type == TokenType.EQUALS:
                    self._advance()
                    self._parse_expression(attribute=True)

        self._expect(TokenType.SEMICOLON)

    def _parse_option_command(self):
        """Parse the OPTION command and persist option values.

        Supports forms such as:
            OPTION, RBARC=true, THIN_FOC=false;
            OPTION, ECHO;
            OPTION, -WARN;
            OPTION, -INFO -DEBUG, RBARC=FALSE -WARN;

        As in MAD-X, options need no comma between them: its command scanner
        (mad_cmdin.c, scan_in_cmd) skips commas instead of requiring them. Only a
        number, as in FDSTEP=1E-3, needs a comma after it.
        """
        self._advance()  # skip 'option'

        first = True
        while self._current().type == TokenType.COMMA or (
            not first
            and self._current().type in (TokenType.MINUS, TokenType.IDENTIFIER)
        ):
            first = False
            if self._current().type == TokenType.COMMA:
                self._advance()

            negate = False
            if self._current().type == TokenType.MINUS:
                negate = True
                self._advance()

            if self._current().type != TokenType.IDENTIFIER:
                break

            opt_name = self._advance().value.lower()

            if self._current().type in (TokenType.EQUALS, TokenType.COLON_EQUALS):
                self._advance()
                expr = self._parse_expression(
                    attribute=True, negated_flags=opt_name != "fdstep"
                )
                value = self.context.evaluate(expr)
            else:
                # Bare flag means "set true" unless explicitly negated.
                value = 0.0 if negate else 1.0

            # A leading "-" explicitly disables the option.
            if negate:
                value = 0.0

            self.context.set_option(opt_name, value)

        self._expect(TokenType.SEMICOLON)

    def _parse_call_command(self):
        """
        Parse the CALL command.

        Supports both MAD-X and MAD-8 syntax:
          CALL, FILE="other_file";
          CALL, FILENAME="other_file";

        The called file is read and parsed. If the called file contains a
        RETURN statement, parsing stops at that point. Called files may
        themselves contain CALL statements to any depth.
        """
        self._advance()  # skip 'call'

        filename = None

        while self._current().type == TokenType.COMMA:
            self._advance()  # skip comma

            if self._current().type != TokenType.IDENTIFIER:
                break

            attr_name = self._advance().value.lower()

            if attr_name in ("file", "filename"):
                self._expect(TokenType.EQUALS)
                if self._current().type == TokenType.STRING:
                    filename = self._advance().value
                elif self._current().type == TokenType.IDENTIFIER:
                    # Some MAD-X files use unquoted filenames
                    filename = self._advance().value
                else:
                    raise self._error("Expected filename after FILE=")
            else:
                # Unknown attribute, skip its value
                if self._current().type == TokenType.EQUALS:
                    self._advance()
                    self._parse_expression(attribute=True)

        self._expect(TokenType.SEMICOLON)

        if filename is None:
            raise self._error("CALL command requires FILE= or FILENAME= attribute")

        # Resolve CALL path. MAD-X decks in the wild can mix styles:
        # - include-file relative paths (current file directory)
        # - top-level model relative paths (root parse directory)
        # - process CWD relative paths
        if os.path.isabs(filename):
            resolved = filename
            attempted = [resolved]
        else:
            attempted = []
            candidates = []
            if self._current_file and self._current_file != "<string>":
                candidates.append(
                    os.path.join(
                        os.path.dirname(os.path.abspath(self._current_file)), filename
                    )
                )
            if self._root_dir:
                candidates.append(os.path.join(self._root_dir, filename))
            candidates.append(os.path.abspath(filename))

            # Keep order, drop duplicates.
            seen = set()
            unique_candidates = []
            for c in candidates:
                if c not in seen:
                    seen.add(c)
                    unique_candidates.append(c)

            resolved = unique_candidates[0]
            attempted = unique_candidates
            for c in unique_candidates:
                if os.path.isfile(c):
                    resolved = c
                    break

        if not os.path.isfile(resolved):
            raise self._error(
                f"CALL: File '{filename}' not found (tried: {', '.join(attempted)})"
            )

        # Save parser state
        saved_tokens = self.tokens
        saved_pos = self.pos
        saved_file = self._current_file

        try:
            # Parse the called file
            self._current_file = resolved
            with open(resolved, "r") as f:
                text = f.read()

            lexer = MADXLexer(text, file=self._current_file)
            self.tokens = lexer.tokenize()
            self.pos = 0

            while self._current().type != TokenType.EOF:
                self._parse_statement()
                self._skip_semicolons()
        except _ReturnStatement:
            # RETURN was encountered in the called file — stop reading it
            pass
        finally:
            # Restore parser state
            self.tokens = saved_tokens
            self.pos = saved_pos
            self._current_file = saved_file

    # =========================================================================
    # Public Interface (backward compatible with old parser)
    # =========================================================================

    @property
    def beam(self) -> dict:
        """Get beam parameters as a dictionary (backward compatible)."""
        return {
            "particle": self.context.beam.particle,
            "energy": self.context.beam.energy,
        }

    @property
    def sequence(self) -> dict:
        """Get selected sequence (backward compatible)."""
        return {"name": self.context.selected_sequence or ""}

    def _flatten_line(self, line_name: str) -> list[str]:
        """Recursively flatten a line definition to element names."""
        line_name = line_name.lower()

        if line_name not in self.context.lines:
            # It might be a direct element reference
            if line_name in self.context.elements:
                return [line_name]
            raise self._error(f"Unknown line or element: {line_name}")

        line = self.context.lines[line_name]
        result = []

        for elem in line.elements:
            if isinstance(elem, dict):
                multiplier = elem.get("multiplier", 1)
                reversed_flag = elem.get("reversed", False)

                if "elements" in elem:
                    # Nested group
                    for _ in range(multiplier):
                        inner = []
                        for inner_elem in elem["elements"]:
                            inner.extend(self._process_line_element(inner_elem))
                        if reversed_flag:
                            inner = inner[::-1]
                        result.extend(inner)
                elif "name" in elem:
                    name = elem["name"]
                    for _ in range(multiplier):
                        expanded = self._flatten_line(name)
                        if reversed_flag:
                            expanded = expanded[::-1]
                        result.extend(expanded)

        return result

    def _process_line_element(self, elem) -> list[str]:
        """Process a single line element specification."""
        if isinstance(elem, str):
            return self._flatten_line(elem)

        if isinstance(elem, dict):
            multiplier = elem.get("multiplier", 1)
            reversed_flag = elem.get("reversed", False)

            if "elements" in elem:
                inner = []
                for inner_elem in elem["elements"]:
                    inner.extend(self._process_line_element(inner_elem))
                if reversed_flag:
                    inner = inner[::-1]
                return inner * multiplier
            elif "name" in elem:
                expanded = self._flatten_line(elem["name"])
                if reversed_flag:
                    expanded = expanded[::-1]
                return expanded * multiplier

        return []

    def _iter_line_references(self, elem) -> list[str]:
        """Yield line/element names referenced inside a LINE definition."""
        if isinstance(elem, str):
            return [elem.lower()]

        if isinstance(elem, dict):
            refs = []
            if "name" in elem and isinstance(elem["name"], str):
                refs.append(elem["name"].lower())
            if "elements" in elem:
                for inner in elem["elements"]:
                    refs.extend(self._iter_line_references(inner))
            return refs

        return []

    def _root_lines(self) -> list[str]:
        """Return top-level LINE/SEQUENCE definitions not referenced by other lines."""
        referenced_lines = set()
        for line in self.context.lines.values():
            for elem in line.elements:
                for ref in self._iter_line_references(elem):
                    if ref in self.context.lines:
                        referenced_lines.add(ref)

        return [
            name for name in self.context.lines.keys() if name not in referenced_lines
        ]

    def _resolve_beamline_name(
        self, *, line_name: Optional[str] = None, sequence_name: Optional[str] = None
    ) -> Optional[str]:
        """Resolve which LINE/SEQUENCE should be expanded into a beamline."""
        if line_name is not None and sequence_name is not None:
            raise MADXInputError(
                "Specify at most one of 'line_name' or 'sequence_name'."
            )

        # Stricter than MAD-X, which warns and continues without this sequence: a typo
        # in USE must not expand another line.
        if line_name is None and sequence_name is None:
            if self.context.unknown_use_error is not None:
                raise self.context.unknown_use_error

        selected = sequence_name or line_name or self.context.selected_sequence
        if selected is not None:
            selected = selected.lower()
            if selected not in self.context.lines:
                kind = "sequence" if sequence_name is not None else "line"
                raise self._error(
                    f"Requested {kind} '{selected}' is not defined in this MAD-X input."
                )
            self.context.selected_sequence = selected
            return selected

        if not self.context.lines:
            return None

        root_lines = self._root_lines()
        if len(root_lines) == 1:
            selected = root_lines[0]
            self.context.selected_sequence = selected
            self.context._warn(
                "No USE command selected an active sequence; inferring unique top-level "
                f"line '{selected}'. Prefer explicit USE, PERIOD={selected}; or pass "
                f"line='{selected}' to the importer."
            )
            return selected

        if len(root_lines) > 1:
            candidates = ", ".join(root_lines[:8])
            if len(root_lines) > 8:
                candidates += ", ..."
            raise self._error(
                "No active sequence selected and multiple top-level lines are defined. "
                "Select one explicitly with USE, PERIOD=... in MAD-X or via "
                f"line='...' / sequence='...' in the importer. Candidates: {candidates}"
            )

        raise self._error(
            "No active sequence selected and no unique top-level line could be inferred."
        )

    def getBeamline(
        self, *, line_name: Optional[str] = None, sequence_name: Optional[str] = None
    ) -> list[dict]:
        """
        Get the beamline as a list of element dictionaries.

        Returns a list compatible with the old parser format.
        """
        beamline_name = self._resolve_beamline_name(
            line_name=line_name, sequence_name=sequence_name
        )
        if beamline_name is None:
            return []

        # Flatten the line to get element names
        element_names = self._flatten_line(beamline_name)

        # Build the beamline
        beamline = []
        for name in element_names:
            if name in self.context.elements:
                elem = self.context.elements[name]

                # Re-evaluate any deferred expressions
                attrs = {}
                for attr_name, value in elem.attributes.items():
                    if attr_name in elem.attribute_exprs:
                        attrs[attr_name] = self.context.evaluate(
                            elem.attribute_exprs[attr_name]
                        )
                    else:
                        attrs[attr_name] = value

                # Remove the MAD-X "type" attribute (a user annotation)
                # so it doesn't overwrite the element's actual type
                attrs.pop("type", None)

                elem_dict = {
                    "name": elem.name,
                    "type": elem.type,
                    **attrs,
                }
                beamline.append(elem_dict)
            else:
                self._warn(f"Element '{name}' referenced but not defined")

        return beamline

    def getParticle(self) -> str:
        """Get the particle type."""
        return self.context.beam.particle

    def getEtot(self) -> float:
        """Get total energy in GeV."""
        return self.context.beam.energy

    def getFreq0(self) -> float:
        """Get revolution frequency in Hz."""
        return self.context.beam.freq0

    def getOption(self, name: str, default: Any = 0.0) -> Any:
        """Get an OPTION value from the parsed MAD-X input."""
        return self.context.get_option(name, default)

    def getOptions(self) -> dict[str, Any]:
        """Get all parsed OPTION values."""
        return dict(self.context.options)

    def getVariable(self, name: str) -> Any:
        """Get a variable value."""
        return self.context.get_variable(name)

    def getElement(self, name: str) -> Optional[Element]:
        """Get an element by name."""
        return self.context.elements.get(name.lower())

    def getLine(self, name: str) -> Optional[Line]:
        """Get a line by name."""
        return self.context.lines.get(name.lower())

    def __str__(self) -> str:
        """String representation with lattice information."""
        if not self.context.selected_sequence:
            return "No sequence selected."

        try:
            beamline = self.getBeamline()
        except Exception as e:
            return f"Error getting beamline: {e}"

        if not beamline:
            return "Empty beamline."

        length = 0.0
        type_counts = {}

        for elem in beamline:
            if "l" in elem:
                length += elem["l"]
            elem_type = elem.get("type", "unknown")
            type_counts[elem_type] = type_counts.get(elem_type, 0) + 1

        sign = "*" * 70
        lines = [
            sign,
            "MAD-X Parser Information:",
            f"         length: {length:.6f} [m]",
            f"      #elements: {len(beamline)}",
        ]

        for elem_type, count in sorted(type_counts.items()):
            lines.append(f"            * #{elem_type}: {count}")

        lines.extend(
            [
                "           beam:",
                f"            *     particle: {self.context.beam.particle}",
                f"            * total energy: {self.context.beam.energy} [GeV]",
                sign,
            ]
        )

        return "\n".join(lines)
