.. _theory-beambeam:

Weak-Strong Beam-Beam Interaction
=================================

The **BeamBeam3D** element (``beam_beam_3d`` in an inputs file) models the collision of the tracked
particle beam (the *weak* beam) with an opposing *strong* beam of fixed Gaussian shape, as in a
collider. It is a thin element: the whole collision is applied at one location :math:`s`, and the
reference particle is not changed.

The element is a port of the ``BeamBeamBiGaussian3D`` element of Xfields, part of the
`Xsuite <https://xsuite.readthedocs.io>`__ code suite. It reproduces that element particle by
particle, see :ref:`theory-beambeam-validation`.

Model
-----

The strong beam is cut into :math:`N_s` longitudinal slices. Each slice is a 2D Gaussian charge
distribution with intensity :math:`N_k`, centroid :math:`(x_k, p_{x,k}, y_k, p_{y,k}, z_k)` and
transverse second-order moments :math:`\Sigma_{ij,k}` (:math:`i,j \in \{1: x, 2: p_x, 3: y, 4: p_y\}`).
Every weak particle collides with the slices one after the other, from the head to the tail of the
strong bunch, using Hirata's synchro-beam mapping [1]_ in its generalization to coupled beams [2]_:

1. **Coordinates.** The ImpactX phase space :math:`(x, p_x, y, p_y, t, p_t)` is converted to
   :math:`(x, p_x, y, p_y, \zeta, p_\zeta)` with :math:`\zeta = -\beta_0 t` and
   :math:`p_\zeta = -p_t/\beta_0`, where :math:`\zeta > 0` is ahead of the reference particle. An
   optional ``shift`` of the weak beam with respect to the strong beam is subtracted.

2. **Lorentz boost.** The crossing at half angle :math:`\phi` in the plane at angle :math:`\alpha`
   (:math:`\alpha = 0`: horizontal, :math:`\alpha = \pi/2`: vertical crossing) is transformed into a
   head-on collision by a Lorentz boost [1]_. The strong-beam slices are boosted once, when the element
   is created: the slice centroids with the same transformation, and the moments as
   :math:`\Sigma_{12}, \Sigma_{14}, \Sigma_{23}, \Sigma_{34} \to \Sigma/\cos\phi` and
   :math:`\Sigma_{22}, \Sigma_{24}, \Sigma_{44} \to \Sigma/\cos^2\phi`.

3. **Slice by slice**, for every strong slice :math:`k`:

   * The collision point of the particle with the slice is at :math:`S = (\zeta - z_k)/2` from the
     interaction point.
   * The 4x4 moments of the slice are drifted to the collision point, which models the hourglass
     effect, and the angle :math:`\theta` that uncouples them is computed: in the frame rotated by
     :math:`\theta`, the slice is an upright Gaussian with variances :math:`\hat\Sigma_{11}` and
     :math:`\hat\Sigma_{33}`.
   * The transverse field of the slice at the particle is evaluated in that frame, with the
     Bassetti-Erskine formula [3]_ for an elliptic and the closed-form expression for a round beam
     (:math:`|\sigma_x - \sigma_y|` below ``min_sigma_diff``), and rotated back.
   * The particle receives the transverse kick and the change of energy of the synchro-beam map; the
     energy kick includes the change of the beam size and of the coupling angle with :math:`S`.
     The transverse positions change by :math:`-S` times the kick, so the particle meets the next
     slices with the coordinates changed by the slices before.

4. **Inverse boost** back to the lab frame, conversion to the ImpactX coordinates, adding back the
   ``shift``, and subtraction of an optional dipolar effect ``post_subtract`` (all scaled with
   ``scale_strength``).

The strength of a kick is :math:`N_k q_s q_w / (P_0 c)` times the field per unit charge, with the
charges :math:`q_s` of a strong-beam and :math:`q_w` of a weak-beam particle and the reference
momentum :math:`P_0`; ``scale_strength`` scales it.

The Bassetti-Erskine field uses the Faddeeva function :math:`w(z)`, evaluated with the algorithm of
Gautschi [4]_ in the formulation of the CERNLIB routine C335, with the parameters of Xfields.

Strong-beam slices
------------------

The strong beam is given either as explicit slices (``slices_num_particles``, ``slices_z``), or as
a Gaussian bunch of intensity ``num_particles`` and rms length ``sigma_z`` that the element cuts into
``n_slices`` slices. The slicing is a port of the ``TempSlicer`` of Xfields, with three methods
(``slicing_mode``) over :math:`\pm 5\sigma_z`:

* ``unibin``: uniformly spaced slices, with intensities proportional to the Gaussian density at the
  slice centers,
* ``unicharge``: slices of equal charge, each at the center of charge of its bin,
* ``shatilov``: an iterative method between the two, after D. Shatilov.

The transverse slice parameters are given in the lab frame, as one value for all slices or one
value per slice.

The number of slices must resolve the length of the luminous region, the overlap of the two
bunches, :math:`L_i = \sigma_z/\Phi` with the Piwinski angle
:math:`\Phi = \phi \sqrt{\sigma_{z,w}^2 + \sigma_{z,s}^2} / \sqrt{\sigma_{x,w}^2 + \sigma_{x,s}^2}`,
and the vertical beta function :math:`\beta_y^*`. An estimate is

.. math::

   N_s \approx 10\, \frac{\sigma_z}{\min(L_i, \beta_y^*)},

with :math:`\sigma_z` and :math:`\beta_y^*` of the strong beam (:math:`L_i = \infty` head-on).
With too few slices, particles meet only a few slices in the luminous region, and the beam-beam
pinch, and with it the luminosity, is underestimated.

Luminosity
----------

With ``flag_luminosity``, the element records the luminosity of every collision: the integrated
luminosity per bunch crossing, in :math:`1/\mathrm{m}^2`,

.. math::

   \mathcal{L} = \sum_{i} w_i \sum_k N_k\, \rho_k(\hat{\bar x}_{ik}, \hat{\bar y}_{ik}),

the sum over the weak particles :math:`i` with weights :math:`w_i` and the strong slices :math:`k`
of the slice intensity times the normalized 2D Gaussian density :math:`\rho_k` of the slice at the
particle. The density is evaluated as in the collision: at the collision point, in the uncoupled
frame of the slice, with the particle coordinates changed by the kicks of the slices before, so that
the beam-beam pinch of the weak beam is included. This is the soft-Gaussian luminosity of the
Xfields element. Multiplied with the collision frequency, it gives the luminosity per unit time.

The luminosity is computed in a separate pass over the particles before they are pushed, which
repeats the collision of every particle on a copy of its coordinates; with ``flag_luminosity``, the
element thus costs about twice as much. Lost particles do not contribute, and the sum runs over all
MPI ranks.

For two Gaussian bunches 1 and 2 crossing at half angle :math:`\phi` in the horizontal plane,
without hourglass effect and pinch, every beam has its own Piwinski angle
:math:`\Phi_{1,2} = \tan\phi\, \sigma_{z,1,2}/\sigma_{x,1,2}` and effective horizontal size
:math:`\sigma_{x,\mathrm{eff},1,2} = \sigma_{x,1,2}\sqrt{1 + \Phi_{1,2}^2}`, and

.. math::

   \mathcal{L} = \frac{N_1 N_2}{2\pi \sqrt{\sigma_{x,\mathrm{eff},1}^2 + \sigma_{x,\mathrm{eff},2}^2}
                 \sqrt{\sigma_{y,1}^2 + \sigma_{y,2}^2}} .

Asymmetric beams, e.g. the two rings of SuperKEKB, need the parameters of both beams; for identical
bunches, this is :math:`N^2 / (4\pi\sigma_x\sigma_y\sqrt{1+\Phi^2})`. The hourglass effect lowers the
luminosity when the luminous region is not short compared to :math:`\beta_y^*`, and the pinch can
raise it.

.. _theory-beambeam-validation:

Validation
----------

The element is tested particle by particle against Xfields (``tests/python/test_beambeam3d.py``),
for flat and round, coupled and uncoupled strong beams, with and without crossing angle, for
:math:`\beta_0 < 1`, for all slicing methods, and for the luminosity. The two codes agree to
:math:`\approx 10^{-8}` relative to the kick: they use different physical constants (Xfields:
:math:`e` and :math:`\varepsilon_0` of CODATA 2014 and 2010, ImpactX: exact :math:`e` and CODATA 2022
:math:`\varepsilon_0`), which changes all kicks by a factor :math:`1 + 8.6\times10^{-9}`. With the
constants matched, and Xfields on a context that uses the same Faddeeva algorithm (OpenMP CPU or
GPU), they agree to rounding.

Limitations
-----------

* The Lorentz boost treats :math:`(\zeta, p_\zeta)` as Hirata's :math:`(\sigma, \delta)`, which is
  exact for :math:`\beta_0 \to 1`, as in Xfields.
* The strong beam is rigid: it is not changed by the collision (weak-strong model), and its slices
  have no energy spread.
* Beamstrahlung and Bhabha scattering of the Xfields element are not included.
* The linear transport map of the element is the identity: envelope tracking does not see the
  beam-beam interaction.
* ``reverse()`` does not invert the element, and spin tracking is not supported.
* The CERNLIB Faddeeva function has errors up to :math:`1.6 \times 10^{-5}` (instead of the nominal
  absolute accuracy of :math:`0.5\times 10^{-10}`) in a small region of the complex plane near
  :math:`z \approx 5.04 + 4.28i`, the corner of the region where it uses a Taylor series. Rare
  particles of flat beams can sample it.

References
----------

.. [1] K. Hirata, H. Moshammer and F. Ruggiero, *A symplectic beam-beam interaction with energy
   change*, Part. Accel. **40**, 205 (1993).
.. [2] L. H. A. Leunissen, F. Schmidt and G. Ripken, *6D beam-beam kick including coupled motion*,
   Phys. Rev. ST Accel. Beams **3**, 124002 (2000).
.. [3] M. Bassetti and G. A. Erskine, *Closed expression for the electrical field of a
   two-dimensional Gaussian charge*, CERN-ISR-TH/80-06 (1980).
.. [4] W. Gautschi, *Efficient computation of the complex error function*, SIAM J. Numer. Anal.
   **7**, 187 (1970).
