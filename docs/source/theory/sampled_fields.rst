.. _theory-sampled-fields:

Fields on a Grid
================

The element :py:class:`impactx.elements.AppliedField` can take samples of a static magnetic field :math:`\mathbf{B}` on a uniform 3D grid, e.g., from a field solver or a measurement.
Symplectic integration needs the vector potential :math:`\mathbf{A}` of this field.

Vector Potential
----------------

In each plane of samples with constant :math:`z`, the vector potential follows from integrals of the field along the lines of the grid, starting on the axis:

.. math::

   A_x &= - \frac{1}{2} \int_0^y B_z(x,y') \, dy' , \qquad
   A_y = \frac{1}{2} \int_0^x B_z(x',y) \, dx' , \\
   A_z &= \frac{1}{2} \int_0^y \left[ B_x(x,y') + B_x(0,y') \right] dy' - \frac{1}{2} \int_0^x \left[ B_y(x',y) + B_y(x',0) \right] dx' .

This is the mean of the two potentials from paths along :math:`x`, then :math:`y`, and along :math:`y`, then :math:`x`.
Where :math:`B_z` vanishes, the canonical momenta of the particles are their kinetic momenta.

Between the samples, :math:`\mathbf{A}` is interpolated with cubic B-splines in :math:`x`, :math:`y` and :math:`z`.
The field that acts on the particles and their spins is the curl of the splines.
It is continuous and fulfills :math:`\nabla \cdot \mathbf{B} = 0`, and the integration is symplectic, also if the samples have errors.

Resolution and Extent
---------------------

* The error of the interpolated field is of third order in the distance of the samples.
* The field between two planes of samples only acts on the particles if the integration evaluates it: the steps of the integration, ``ds / (nslice * mapsteps)``, should not be much larger than the distance of the samples in :math:`z`.
* The grid spans the element from its entrance to its exit.
  A field that does not vanish there ends abruptly, and the longitudinal field of such a fringe is missing.
* Particles that leave the grid in :math:`x` or :math:`y` are lost, because their field is unknown.
  A formula for the vector potential does not have such a limit.
