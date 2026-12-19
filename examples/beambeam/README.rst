.. _examples-beambeam:

Weak-Strong Beam-Beam Collision at Several Colliders
====================================================

This example simulates one collision of a weak particle bunch with a sliced Gaussian strong bunch,
with the 6D weak-strong beam-beam element ``BeamBeam3D`` (see :ref:`theory-beambeam`), for

* FCC-ee at the Z pole and at the :math:`t\bar{t}` threshold (LCC lattice v106, K. Oide, 2026),
* a 10 TeV muon collider (IMCC design, 5 TeV per beam, `arXiv:2407.12450 <https://arxiv.org/abs/2407.12450>`__),
* HL-LHC (7 TeV protons, :math:`\beta^* = 1.5` m, head-on),
* SuperKEKB, with asymmetric beams: the low-energy ring (4 GeV :math:`e^+`) colliding with the high-energy ring
  (7 GeV :math:`e^-`), and vice versa.

For FCC-ee, the bunch length, energy spread and vertical emittance are those at equilibrium with beamstrahlung.
The weak bunch is a matched 6D Gaussian at the interaction point, drawn with a seeded random number generator
(10000 particles, the same draws for all colliders), and has the parameters of the respective beam.
The strong bunch is given by its intensity, rms bunch length and transverse moments at the interaction point, and
the element cuts it into longitudinal slices (``slicing_mode="shatilov"``).
The number of slices is estimated as :math:`10\,\sigma_z / \min(L_i, \beta_y^*)` of the strong bunch, with the
length of the luminous region :math:`L_i = \sigma_z/\Phi` and the Piwinski angle :math:`\Phi`, rounded up to a
power of 2, except for HL-LHC (20 slices instead of the estimated one) and FCC-ee Z (256 instead of 512).

The element records the luminosity per bunch crossing.
The analysis compares it to the analytic luminosity of two Gaussian bunches crossing at an angle,

.. math::

   L_{IP} = \frac{N_1 N_2}{2\pi \sqrt{\sigma_{x,\mathrm{eff},1}^2 + \sigma_{x,\mathrm{eff},2}^2}\sqrt{\sigma_{y,1}^2 + \sigma_{y,2}^2}},
   \qquad
   \sigma_{x,\mathrm{eff},i} = \sigma_{x,i}\sqrt{1 + \Phi_i^2}, \quad \Phi_i = \frac{\sigma_{z,i}}{\sigma_{x,i}}\tan\phi,

which uses the parameters of both beams for SuperKEKB.
It neglects the hourglass effect, which lowers the luminosity when the luminous region is not short compared to
:math:`\beta_y^*`, and the pinch of the weak beam by the strong beam, which raises it.

In this test, the luminosity must be between 0.75 and 1.02 times :math:`L_{IP}`, agree with :math:`L_{IP}` within 1%
for HL-LHC (short luminous region), and agree with the expected values for this setup.
The kicks must be focusing for beams of opposite charge, and defocusing for the two proton beams of HL-LHC.

If Xsuite is installed, the analysis also compares the kicks and the luminosity, particle by particle, with the
``BeamBeamBiGaussian3D`` element of Xfields, which this element is ported from.
The two codes use different physical constants, so they agree to :math:`\approx 10^{-8}` relative to the kick.


Run
---

This example can **only** be run with **Python**:

* **Python** script: ``python3 run_beambeam.py``

For `MPI-parallel <https://www.mpi-forum.org>`__ runs, prefix these lines with ``mpiexec -n 4 ...`` or ``srun -n 4 ...``, depending on the system.

.. literalinclude:: run_beambeam.py
   :language: python3
   :caption: You can copy this file from ``examples/beambeam/run_beambeam.py``.

The collider parameters and formulas are shared by the scripts of this example:

.. dropdown:: Script ``beambeam_parameters.py``

   .. literalinclude:: beambeam_parameters.py
      :language: python3
      :caption: You can copy this file from ``examples/beambeam/beambeam_parameters.py``.


Analyze
-------

We run the following script to analyze correctness:

.. dropdown:: Script ``analysis_beambeam.py``

   .. literalinclude:: analysis_beambeam.py
      :language: python3
      :caption: You can copy this file from ``examples/beambeam/analysis_beambeam.py``.


Visualize
---------

You can run the following script to visualize the kicks of the weak particles:

.. dropdown:: Script ``plot_beambeam.py``

   .. literalinclude:: plot_beambeam.py
      :language: python3
      :caption: You can copy this file from ``examples/beambeam/plot_beambeam.py``.
