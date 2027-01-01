/* Copyright 2022-2026 The ImpactX Community
 *
 * Authors: Axel Huebl, Chad Mitchell
 * License: BSD-3-Clause-LBNL
 */
#include "ElementMixins.H"

#include <nanobind/eval.h>


void impactx::python::init_element_mixins (nb::module_ & mixin_module)
{
    // The implementation of these properties is in MixinBinding
    nb::exec(R"PY(
from __future__ import annotations

import abc


class Named(abc.ABC):
    """Lattice elements with a user-defined name"""

    __slots__ = ()

    @property
    @abc.abstractmethod
    def name(self) -> str | None:
        """user-defined and not necessarily unique name, None if not set"""

    @name.setter
    @abc.abstractmethod
    def name(self, arg: str, /) -> None: ...

    @property
    @abc.abstractmethod
    def has_name(self) -> bool:
        """true if the element has a name"""


class Thick(abc.ABC):
    """Lattice elements with finite length"""

    __slots__ = ()

    @property
    @abc.abstractmethod
    def ds(self) -> float:
        """segment length in m"""

    @ds.setter
    @abc.abstractmethod
    def ds(self, arg: float, /) -> None: ...

    @property
    @abc.abstractmethod
    def nslice(self) -> int:
        """number of slices used for the application of space charge"""

    @nslice.setter
    @abc.abstractmethod
    def nslice(self, arg: int, /) -> None: ...


class Thin(abc.ABC):
    """Lattice elements with zero length"""

    __slots__ = ()

    @property
    @abc.abstractmethod
    def ds(self) -> float:
        """segment length in m"""

    @property
    @abc.abstractmethod
    def nslice(self) -> int:
        """number of slices used for the application of space charge"""


class Alignment(abc.ABC):
    """Lattice elements with alignment errors"""

    __slots__ = ()

    @property
    @abc.abstractmethod
    def dx(self) -> float:
        """horizontal translation error in m"""

    @dx.setter
    @abc.abstractmethod
    def dx(self, arg: float, /) -> None: ...

    @property
    @abc.abstractmethod
    def dy(self) -> float:
        """vertical translation error in m"""

    @dy.setter
    @abc.abstractmethod
    def dy(self, arg: float, /) -> None: ...

    @property
    @abc.abstractmethod
    def rotation(self) -> float:
        """rotation error in the transverse plane in degree"""

    @rotation.setter
    @abc.abstractmethod
    def rotation(self, arg: float, /) -> None: ...


class PipeAperture(abc.ABC):
    """Lattice elements inside a beam pipe with an elliptical aperture"""

    __slots__ = ()

    @property
    @abc.abstractmethod
    def aperture_x(self) -> float:
        """horizontal aperture in m; zero or less removes the aperture restriction"""

    @aperture_x.setter
    @abc.abstractmethod
    def aperture_x(self, arg: float, /) -> None: ...

    @property
    @abc.abstractmethod
    def aperture_y(self) -> float:
        """vertical aperture in m; zero or less removes the aperture restriction"""

    @aperture_y.setter
    @abc.abstractmethod
    def aperture_y(self, arg: float, /) -> None: ...


class RepeatedMask(abc.ABC):
    """Lattice elements with an aperture mask that can be repeated periodically"""

    __slots__ = ()

    @property
    @abc.abstractmethod
    def repeat_x(self) -> float:
        """horizontal period for repeated aperture masking in m; zero disables the repetition"""

    @repeat_x.setter
    @abc.abstractmethod
    def repeat_x(self, arg: float, /) -> None: ...

    @property
    @abc.abstractmethod
    def repeat_y(self) -> float:
        """vertical period for repeated aperture masking in m; zero disables the repetition"""

    @repeat_y.setter
    @abc.abstractmethod
    def repeat_y(self, arg: float, /) -> None: ...

    @property
    @abc.abstractmethod
    def shift_odd_x(self) -> bool:
        """horizontal shift of every 2nd (odd) vertical period by repeat_x / 2"""

    @shift_odd_x.setter
    @abc.abstractmethod
    def shift_odd_x(self, arg: bool, /) -> None: ...

    @abc.abstractmethod
    def set_repeat(self, repeat_x: float, repeat_y: float, shift_odd_x: bool) -> None:
        """Set the periods and the odd-row shift at once."""


del abc
)PY", mixin_module.attr("__dict__"));
}
