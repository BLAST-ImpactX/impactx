/* Copyright 2022-2026 The ImpactX Community
 *
 * Authors: Ryan Sandberg, Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#include "pyImpactX.H"

#include <particles/ReferenceParticle.H>
#include <particles/transformation/CoordinateTransformation.H>

using namespace impactx;

void init_transformation(nb::module_& m)
{
    m.def("coordinate_transformation",
        &transformation::CoordinateTransformation,
        nb::arg("pc"),
        nb::arg("direction"),
        "Transform coordinates from fixed s to fixed t or vice versa, using the reference energy pc.ref.pt at the time of the call."
    );
}
