Tides
=====

Tidal forcing in CROCO is applied through the open boundaries, through the
2D/3D climatologies used for nudging, and optionally through the
astronomical tide-generating potential inside the domain. The tidal signal
is rebuilt at every time step from harmonic constants (amplitude and phase
of each tidal constituent) read from the forcing file.

Two methods are available to rebuild the tide from these harmonics:

* the **classic method** (default): the harmonics given in the forcing file
  already include the nodal corrections and the astronomical arguments for
  the simulated period, and CROCO only sums the constituents;
* the **MAS method** (``TIDES_MAS``): the forcing file contains the raw
  harmonic constants of a tidal atlas, and CROCO computes the nodal
  corrections and astronomical arguments online from the model date, using
  the SHOM harmonic prediction method (Simon, 2013).

**Related CPP options:**

=================== ============================================================
TIDES               Activate tidal forcing
SSH_TIDES           Process and use tidal sea level data
UV_TIDES            Process and use tidal current data
POT_TIDES           Process and use tidal potential data
OBC_REDUCED_PHYSICS | Compute tidal velocity from tidal elevation
                    | in case tidal current is not available
TIDES_MAS           | Online harmonic prediction of sea level, currents and
                    | potential with the SHOM method (Simon), including nodal
                    | corrections
TIDERAMP            | Apply ramping on tidal forcing (1 day) at initialization.
                    | Can be left defined when restarting the model
=================== ============================================================

.. warning:: 

  CROCO works better if both tidal elevation and tidal velocity are given. 
  In case you don't have velocity harmonics (not defined ``UV_TIDES``) 
  a set of reduced equation is available to compute velocity from SSH 
  (``OBC_REDUCED_PHYSICS``) 

*Preselected options:*
::

  # ifdef TIDES
  #  define SSH_TIDES
  #  define UV_TIDES
  #  define POT_TIDES
  #  undef  TIDES_MAS
  #  ifndef UV_TIDES
  #   define OBC_REDUCED_PHYSICS
  #  endif
  #  define TIDERAMP
  # endif

*Coastal case options with TIDES_MAS:*
::

  # ifdef TIDES
  #  define SSH_TIDES
  #  define UV_TIDES
  #  define POT_TIDES
  #  define TIDES_MAS
  #  ifndef UV_TIDES
  #   define OBC_REDUCED_PHYSICS
  #  endif
  #  define TIDERAMP
  # endif


Tidal harmonic decomposition
----------------------------

The tide at a given location is the sum of :math:`n` tidal constituents
(M2, S2, N2, K2, K1, O1, P1, Q1, ...):

.. math::

   h(t) = \sum_{i=1}^{n} f_i(t)\,A_i \cos\bigl(V_{0,i} + q_i\,t + u_i(t) - g_i\bigr)

where:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Symbol
     - Description
   * - :math:`A_i,\,g_i`
     - Harmonic constants: amplitude and phase lag (Greenwich phase) of
       constituent :math:`i`, provided by a tidal atlas (TPXO, FES, ...)
   * - :math:`q_i`
     - Angular frequency of constituent :math:`i` (derived from its Doodson
       number), :math:`q_i = 2\pi/T_i`
   * - :math:`V_{0,i}`
     - Equilibrium (astronomical) phase of constituent :math:`i` at the time
       origin
   * - :math:`f_i(t)`
     - Nodal correction factor (amplitude), slowly varying in time
   * - :math:`u_i(t)`
     - Nodal correction (phase), slowly varying in time

:math:`A_i` and :math:`g_i` depend only on the location, whereas
:math:`V_{0,i}`, :math:`f_i` and :math:`u_i` depend only on the date.
:math:`f_i` and :math:`u_i` follow the 18.6-year lunar nodal cycle and vary
by a few percent over one year. The classic and MAS methods differ in where
these astronomical terms are computed.

Tidal currents are described for each constituent by a tidal ellipse: semi
major axis :math:`C_{max}`, semi minor axis :math:`C_{min}`, inclination
:math:`\theta` (counterclockwise from East) and phase :math:`\varphi`.


.. _tide-classic-method:

Classic method
--------------

This is the default method (``TIDES_MAS`` undefined).

The astronomical terms are computed by the pre-processing tools
(``croco_tools`` / ``croco_pytools``) for the start date of the simulation
and included in the harmonics written in the forcing file:

.. math::

   A^{*}_i = f_i\,A_i, \qquad
   \varphi_i = g_i - V_{0,i} - u_i

with :math:`V_{0,i}` referenced to tidal phase at the CROCO time origin 
(1900-01-01 00:00:00). The tidal elevation is then:

.. math::

   \eta_T(x,y,t) = r \sum_{i=1}^{N_{tides}}
       A^{*}_i(x,y) \cos\left(\frac{2\pi\,t}{T_i} - \varphi_i(x,y)\right)

where :math:`t` is the model time (in seconds since the time origin) and
:math:`T_i` the period of constituent :math:`i`. The tidal potential is
computed in the same way from ``tide_Pamp`` and ``tide_Pphase``.

Tidal currents are rebuilt from the ellipse parameters at rho points following 
the same logic

.. warning::

   The nodal corrections :math:`f_i, u_i` are frozen at the date used to
   build the forcing file. This is suitable for simulations of up to about
   one year. For longer simulations, or if the start date is changed, the
   tidal forcing file must be rebuilt.


.. _tide-mas-method:

MAS method
----------

With ``TIDES_MAS``, CROCO performs an online tidal prediction using the
SHOM harmonic method (Simon, 2013).

The forcing file contains the raw harmonic constants :math:`A_i, g_i`
interpolated from the atlas, **without** nodal corrections.

.. warning::

   Constituents are identified by their **period only**. A constituent whose
   period does not match a catalogue period within :math:`10^{-4}` h is not
   recognised by MAS. Check the ``tide_period`` values of your forcing file
   against the table below.

The prediction is done for the sea level (``SSH_TIDES``), the barotropic
currents (``UV_TIDES``) and the tidal potential (``POT_TIDES``). Its spatial
extent depends on the forcing strategy:

* with ``ZCLIMATOLOGY`` / ``M2CLIMATOLOGY``: at every grid point inside nudging area;
* with ``Z_FRC_BRY`` / ``M2_FRC_BRY`` only: at the open boundary points only;
* the tidal potential is always predicted over the whole domain.

.. important::

    With **TIDES_MAS** the user only needs an atlas with tidal harmonics
    (elevation, currents and potential) interpolated on the CROCO grid. The
    harmonics do not need to include the nodal corrections in their
    amplitude and phase, as in the classic method. The same forcing file can
    therefore be used for any simulated period, and the tide remains correct
    over multi-year simulations.

.. note::

   The model dates must follow the Gregorian calendar.

MAS tidal constituents
^^^^^^^^^^^^^^^^^^^^^^

The MAS catalogue (``tide_data`` in ``mod_tides_mas.F90``) contains 144
constituents, grouped by species. Each constituent is defined by its Doodson
number, from which CROCO computes its frequency. Names are given as in the code, for information only.

.. raw:: html

   <details>
   <summary><b>Show / hide the list of MAS tidal constituents (144)</b></summary>

.. csv-table::
   :file: ./_data/tides_mas_constituents.csv
   :header-rows: 1
   :widths: 25 25 25 25

.. raw:: html

   </details>


Forcing file
------------

The tidal harmonics are stored in the forcing file (``croco_frc.nc``), on
rho points, with one record per constituent:

::

  dimensions:
          xi_rho = ... ;
          eta_rho = ... ;
          tide_period = 8 ;
  variables:
          float tide_period(tide_period) ;
                  tide_period:units = "Hours" ;
          float tide_Eamp(tide_period, eta_rho, xi_rho) ;
                  tide_Eamp:long_name = "Tidal elevation amplitude" ;
                  tide_Eamp:units = "Meter" ;
          float tide_Ephase(tide_period, eta_rho, xi_rho) ;
                  tide_Ephase:long_name = "Tidal elevation phase" ;
                  tide_Ephase:units = "Degrees" ;
          float tide_Cmax(tide_period, eta_rho, xi_rho) ;
                  tide_Cmax:long_name = "Maximum tidal current, ellipse semi-major axis" ;
                  tide_Cmax:units = "Meter second-1" ;
          float tide_Cmin(tide_period, eta_rho, xi_rho) ;
                  tide_Cmin:long_name = "Minimum tidal current, ellipse semi-minor axis" ;
                  tide_Cmin:units = "Meter second-1" ;
          float tide_Cangle(tide_period, eta_rho, xi_rho) ;
                  tide_Cangle:long_name = "Tidal current inclination angle" ;
                  tide_Cangle:units = "Degrees between semi-major axis and East" ;
          float tide_Cphase(tide_period, eta_rho, xi_rho) ;
                  tide_Cphase:long_name = "Tidal current phase angle" ;
                  tide_Cphase:units = "Degrees" ;
          float tide_Pamp(tide_period, eta_rho, xi_rho) ;
                  tide_Pamp:long_name = "Tidal potential amplitude" ;
                  tide_Pamp:units = "Meter" ;
          float tide_Pphase(tide_period, eta_rho, xi_rho) ;
                  tide_Pphase:long_name = "Tidal potential phase" ;
                  tide_Pphase:units = "Degrees" ;

The meaning of amplitudes and phases depends on the method:

=================== =============================== ==============================
                    Classic method                  MAS method
=================== =============================== ==============================
Amplitude           :math:`f_i A_i`                 :math:`A_i`
Phase               :math:`g_i - V_{0,i} - u_i`     :math:`g_i` (Greenwich)
Depends on date     yes (start of the simulation)   no
=================== =============================== ==============================

See the tutorial :doc:`../tutos/tutos.14.tides` for the generation of the
forcing file (Matlab or Python version).

**Reference:**

Simon, B. (2013). *Coastal Tides*. Institut océanographique / SHOM.
https://diffusion.shom.fr/coastal-tides-version-anglaise-de-la-maree-oceanique-cotiere.html
