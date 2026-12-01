
 .. role:: cpp(code)
    :language: c++

 .. _CouplingToWW3:

Coupling To WW3
===============

ERF is coupled to the wave model WaveWatch III (WW3) through
`COASTER <https://github.com/erf-model/COASTER>`_, which runs ERF as a library,
exchanges with WW3 and documents how to build and run the coupled model. The
coupling used to be built into ERF with ``USE_WW3_COUPLING``; that option, the
``Submodules/WW3`` submodule and the ``Exec/CanonicalTests/ABL/WW3_coupling``
case are gone, and the case now lives in COASTER as ``Exec/WW3_ABL``.

ERF keeps the atmosphere side. WW3 is forced with ERF's near-surface wind
magnitude and direction,

.. math::

  U_{wind} = \sqrt{u^{2} + v^2}, \qquad \theta = \mathrm{arctan}{\frac{v}{u}},

and returns the significant wave height :math:`H_s` and mean wavelength
:math:`L`, from which the surface layer computes the sea-surface roughness with
``erf.most.roughness_type_sea = wave_coupled`` (see :ref:`sec:surface_layer`):

.. math::
  z_{0} = 1200\, H_s \left(\frac{H_s}{L}\right)^{4.5} + \frac{0.11 \nu}{u_*}

The driver interface
--------------------

A driver uses these ``ERF`` member functions:

- ``EnableDriverWaveCoupling()``, called before ``InitData()``, has ERF allocate the level-0
  wave height and wavelength. They hold zero until the first ``SetWaveFields``.
- ``GetWaveForcingWind(speed, dir)`` defines ``speed`` and ``dir`` on ERF's level-0 2D layout
  and fills them with the wind the wave model is forced with: :math:`U_{wind}` and
  :math:`\theta` above, at the cell centers of the highest cell whose center is at or below
  10 m (the lowest cell when :math:`\Delta z \ge 10` m). :math:`\theta` is measured
  counterclockwise from the grid :math:`x` axis and lies in :math:`(-\pi/2, 3\pi/2)`; the
  components are along the grid axes, not turned to east and north. The grid must have a
  uniform :math:`\Delta z`.
- ``SetWaveFields(hs, lwave)`` copies the wave height and wavelength into level 0 from any 2D
  layout whose boxes cover the level-0 domain, a single box on one rank for instance.
- ``GetWaveFields(hs, lwave)`` returns the level-0 fields the surface layer reads.

ERF does not change its land mask from the wave fields; COASTER checks WW3's land points
against it. Refined levels get no wave fields, so a run with
``erf.most.roughness_type_sea = wave_coupled`` stops at the first refined level that has a
surface layer, as does any run with ``wave_coupled`` and no wave model.
