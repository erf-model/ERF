
 .. role:: cpp(code)
    :language: c++

 .. _CouplingToWW3:

Coupling To WW3
===============

Coupling with WaveWatch III is currently a work in progress.
We have established two-way coupling between ERF and WaveWatch III (WW3),
in which WW3 sends ERF :math:`Hwave` (significant wave height) and :math:`Lwave` (mean wavelength) at the lower boundary,
and ERF sends WW3 the wind magnitude and direction:

.. math::

  U_{wind} = \sqrt{u^{2} + v^2}

.. math::

  \theta = \mathrm{arctan}{\frac{v}{u}}


The bidirectional send and receive currently implemented within the WaveWatch III (WW3) regression test ``ww3_ts3``. This regression test uses the wind velocity :math:`U_{wind}` and wind direction :math:`\theta` sent from ERF to compute an atmospheric source term :math:`S_in` in the ST6 subroutine in WW3. The values for :math:`Hwave` and :math:`Lwave` are then sent to ERF to compute the surface roughness parameter :math:`z_0` through a fixed point iteration:

.. math::
  z_{0} = 1200.0 Hwave (\frac{Hwave}{Lwave})^{4.5} + \frac{0.11 \mu}{u_*}

To run the coupled model:

.. code-block:: bash

    git clone --recursive git@github.com:erf-model/ERF
    cd ERF/Exec/CanonicalTests/ABL/WW3_coupling
    make -j4 USE_WW3_COUPLING=TRUE
    cd ../../../../Submodules/WW3
    ./model/bin/w3_setup model -c gnu -s Ifremer1
    cd regtests
    ./bin/run_cmake_test -C MPMD -n 2 -p mpirun -f -s ST6_PR1_MPI -w work ../model ww3_ts3

Modifications to the problem size and geometry, as well as other parameters can be done in the `inputs_mpmd` file. The `plt` files as well as relevant outputs can be viewed in the `regtests/ww3_ts3/work` directory.

Coupling through a driver
-------------------------

A driver that runs ERF as a library and exchanges with the wave model itself, such as COASTER,
uses these ``ERF`` member functions; the MPMD exchange above is built on the same ones.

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

With a driver, ERF does not change its land mask from the wave fields; checking the two against
each other is left to the driver. Refined levels get no wave fields, so a driver run with
``erf.most.roughness_type_sea = wave_coupled`` stops at the first refined level that has a
surface layer, as does any run with ``wave_coupled`` and no wave model.
