.. _cppdefs:

CPP keys files
--------------

This file defines the CPP keys used by the C-preprocessor when
compiling CROCO. 
The C-preprocessor selects the different parts of the Fortran
code that must be compiled depending on the defined CPP options.
These options are separated into two parts: 
the basic option keys in ``cppdefs.h``
and the advanced options keys in ``cppdefs_dev.h``.

.. note::

    A key listed with a parent key in the **Requires** column is only meaningful when
    that parent key is defined. Keys noted as "auto-derived" in the **Description**
    column are automatically derived from other keys and should not be set directly.

Parallelization and I/O Server
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Only one of ``OPENMP`` / ``MPI`` / ``OPENACC`` may be defined at a time.

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``OPENMP``
     - /
     - Open-MP shared-memory parallelism
   * - ``MPI``
     - /
     - MPI distributed-memory parallelism
   * - ``PARALLEL_FILES``
     - ``MPI``
     - Parallel I/O: each MPI task writes its own file
   * - ``NC4PAR``
     - ``MPI``
     - NetCDF-4 parallel I/O (requires HDF5/NC4)
   * - ``MPI_NOLAND``
     - ``MPI``
     - Skip land-only tiles (load balancing)
   * - ``MPI_TIME``
     - ``MPI``
     - Time MPI communications
   * - ``XIOS``
     - ``MPI``
     - Use the external XIOS I/O server (needs MPI)
   * - ``OPENACC``
     - /
     - OpenACC GPU

Output :

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``FILLVAL``
     - /
     - Write fill value in masked land points

Calendar
^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``USE_CALENDAR``
     - /
     - Absolute date/time mode

Logging
^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``LOGFILE``
     - /
     - Redirect STDOUT to a dedicated ``croco.log`` file

Non-Hydrostatic Option
^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``NBQ``
     - /
     - Non-Boussinesq (non-hydrostatic) solver
   * - ``NBQ_PRECISE``
     - ``NBQ``
     - More precise NBQ time-stepping (slower)
   * - ``NOT_NBQ_AM4``
     - ``NBQ``
     - Disable AM4 time filter in the NBQ solver
   * - ``ACOUSTIC_FORCING``
     - ``NBQ``
     - Activate acoustic source forcing in NBQ mode (ACOUSTIC test case)
   * - ``CROCO_QH``
     - /
     - Quasi-hydrostatic option (advanced)

Nesting (AGRIF)
^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``AGRIF``
     - /
     - Adaptive Mesh Refinement / nesting (1-way by default)
   * - ``AGRIF_2WAY``
     - /
     - 2-way nesting: update parent solution from child

Coupling
^^^^^^^^

``OA_COUPLING`` and ``OW_COUPLING`` both require OASIS-MCT and MPI.

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``OA_COUPLING``
     - /
     - Ocean-Atmosphere coupling via OASIS-MCT  (auto-activates ``READ_PATM`` and ``OBC_PATM``)
   * - ``OA_GRID_UV``
     - ``OA_COUPLING``
     - Interpolate coupling fields on U/V grids
   * - ``OW_COUPLING``
     - /
     - Ocean-Wave coupling via OASIS-MCT (WAVEWATCH III)
   * - ``OW_COUPLING_FULL``
     - ``OW_COUPLING``
     - Full wave-current coupling (otherwise one-way)
   * - ``WAVE_SMFLUX``
     - ``OW_COUPLING``
     - Apply wave-induced surface momentum flux

Open Boundary Conditions — Direction Flags
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Define the sides of the domain that have open boundaries.

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``OBC_EAST``
     - /
     - Open eastern boundary
   * - ``OBC_WEST``
     - /
     - Open western boundary
   * - ``OBC_NORTH``
     - /
     - Open northern boundary
   * - ``OBC_SOUTH``
     - /
     - Open southern boundary

Open Boundary Conditions — Scheme Choices
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Choose one scheme per variable class (M2, M3, T).

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``OBC_M2CHARACT``
     - /
     - Characteristic methods for barotropic velocities
   * - ``OBC_M2ORLANSKI``
     - /
     - Radiative OBC for barotropic velocities
   * - ``OBC_M2SPECIFIED``
     - /
     - Specified (Dirichlet) OBC for barotropic velocities
   * - ``OBC_VOLCONS``
     - /
     - Enforce volume conservation at open boundaries  (use with ``OBC_M2ORLANSKI``)
   * - ``OBC_SPECIFIED_WEST``
     - /
     - Specified (Dirichlet) OBC on western boundary
   * - ``OBC_M3ORLANSKI``
     - /
     - Radiative OBC for baroclinic velocities
   * - ``OBC_M3SPECIFIED``
     - /
     - Specified OBC for baroclinic velocities
   * - ``OBC_TORLANSKI``
     - /
     - Radiative OBC for tracers
   * - ``OBC_TSPECIFIED``
     - /
     - Specified OBC for tracers
   * - ``OBC_TUPWIND``
     - /
     - Upwind OBC for tracers

Tides
^^^^^

``TIDES`` activates the tidal forcing machinery; 
sub-keys select which tidal fields are processed.

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``TIDES``
     - /
     - Activate tidal forcing at open boundaries
   * - ``SSH_TIDES``
     - ``TIDES``
     - Read and apply tidal sea-level data; if neither ``ZCLIMATOLOGY`` nor ``Z_FRC_BRY`` is
       already set, auto-activates ``ZCLIMATOLOGY`` + ``ANA_SSH`` as the default
   * - ``UV_TIDES``
     - ``TIDES``
     - Read and apply tidal current data; if neither ``M2CLIMATOLOGY`` nor ``M2_FRC_BRY`` is
       already set, auto-activates ``M2CLIMATOLOGY`` + ``ANA_M2CLIMA`` as the default
   * - ``POT_TIDES``
     - ``TIDES``
     - Include tidal potential forcing
   * - ``TIDES_MAS``
     - ``TIDES``
     - Harmonic composition to build tide elevation from SHOM (Simon method); requires
       ``USE_CALENDAR``; auto-activates ``MASKING``
   * - ``TIDERAMP``
     - ``TIDES``
     - Ramp tidal forcing over 1 day at start
   * - ``OBC_REDUCED_PHYSICS``
     - ``TIDES``
     - Compute tidal velocity from tidal elevation when tidal current is not available (undef ``UV_TIDES``)

Applications
^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``BIOLOGY``
     - /
     - Biogeochemical modeling (choose model in the Biology section below)
   * - ``STATIONS``
     - /
     - High-frequency output at fixed station points
   * - ``PASSIVE_TRACER``
     - /
     - Add one passive (non-reactive) tracer
   * - ``SUBSTANCE``
     - /
     - Other way to add tracers (required for MUSTANG)
   * - ``MUSTANG``
     - /
     - MUSTANG sediment dynamics model
   * - ``SEDIMENT``
     - /
     - USGS sediment transport model
   * - ``BBL``
     - /
     - Bottom Boundary Layer parameterization
   * - ``OBSTRUCTION``
     - /
     - Sub-grid flow obstruction (e.g. seagrass)

Stochastic / Ensemble
^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``STOGEN``
     - /
     - Stochastic forcing generator
   * - ``ENSEMBLE``
     - /
     - Ensemble mode

Grid Configuration
^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``CURVGRID``
     - /
     - Curvilinear coordinate transformation
   * - ``SPHERICAL``
     - /
     - Longitude/latitude grid positioning
   * - ``MASKING``
     - /
     - Land masking
   * - ``WET_DRY``
     - /
     - Wetting-and-drying scheme
   * - ``NEW_S_COORD``
     - /
     - New (Song & Haidvogel 1994) vertical S-coordinates
   * - ``EW_PERIODIC``
     - /
     - East-West periodic boundary conditions
   * - ``NS_PERIODIC``
     - /
     - North-South periodic boundary conditions

Model Dynamics
^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``SOLVE3D``
     - /
     - Solve 3D primitive equations (baroclinic)
   * - ``UV_COR``
     - /
     - Coriolis terms in momentum equations
   * - ``UV_ADV``
     - /
     - Advection terms in momentum equations
   * - ``NO_FRCFILE``
     - /
     - Run without any external forcing files
   * - ``NO_TEMPERATURE``
     - /
     - Suppress temperature tracer
   * - ``NO_TRACER``
     - /
     - Suppress all tracers (barotropic only)
   * - ``CONST_TRACERS``
     - /
     - Freeze tracers (hold T/S constant; no tracer advection or diffusion)
   * - ``ZONAL_NUDGING``
     - /
     - Zonal mean flow nudging (used with JET)

Barotropic time filter (choose one; ``M2FILTER_POWER`` is the default):

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``M2FILTER_POWER``
     - /
     - Power-law barotropic time filter (default)
   * - ``M2FILTER_COSINE``
     - /
     - Cosine-shaped barotropic time filter
   * - ``M2FILTER_FLAT``
     - /
     - Flat (top-hat) barotropic time filter
   * - ``M2FILTER_NONE``
     - /
     - Disable the smoothed time-averaging weights and switch the barotropic mode to a generalized, tunable AB3-AM4 forward-backward time-stepping scheme instead (weighted by the ``m2filter_alpha`` namelist parameter)

Pressure gradient formulation (advanced; default is the density-Jacobian formulation with cubic
polynomial fit :cite:p:`shchepetkin_method_2003`):

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``PGF_BASIC_JACOBIAN``
     - /
     - Cheaper standard Jacobian formulation (for smooth topography)
   * - ``WJ_GRADP``
     - ``PGF_BASIC_JACOBIAN``
     - Weighted-Jacobian formulation weight (e.g. ``# define WJ_GRADP 0.125``); requires ``PGF_BASIC_JACOBIAN`` (has no effect otherwise)
   * - ``PGF_FLAT_BOTTOM``
     - /
     - Cheaper pressure gradient for flat-bottom cases (drops z-grid x/y gradient terms; only used without ``PGF_BASIC_JACOBIAN``)

Equation of State
^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``SALINITY``
     - /
     - Salinity as an active tracer
   * - ``NONLIN_EOS``
     - /
     - Nonlinear equation of state
   * - ``SPLIT_EOS``
     - ``NONLIN_EOS``
     - Split EOS into adiabatic and compressible parts to reduce pressure-gradient errors
   * - ``RESET_RHO0``
     - /
     - Reset background density rho0 to the initial volume-averaged sigma-t (+1000), to minimize
       Boussinesq errors; auto-enabled by default with linear EOS (undefined ``NONLIN_EOS``) 
       (see ``NO_RESET_RHO0``) (auto-derived) 
   * - ``NO_RESET_RHO0``
     - /
     - Disable the automatic ``RESET_RHO0`` behavior when using linear EOS
   * - ``GRAVITY``
     - /
     - Override default gravity constant (9.81 m/s²); set as ``# define GRAVITY <value>`` in the param.h file

Lateral Forcing (Climatology & Open Boundary)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``CLIMATOLOGY`` activates processing of 3D climatological files used for interior nudging.
``FRC_BRY`` activates open-boundary forcing files.

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``CLIMATOLOGY``
     - /
     - Process 2D/3D climatological data for nudging and open boundary forcing
   * - ``ZCLIMATOLOGY``
     - ``CLIMATOLOGY``
     - Process sea-level climatology
   * - ``M2CLIMATOLOGY``
     - ``CLIMATOLOGY``
     - Process barotropic velocity climatology
   * - ``M3CLIMATOLOGY``
     - ``CLIMATOLOGY``
     - Process baroclinic velocity climatology
   * - ``TCLIMATOLOGY``
     - ``CLIMATOLOGY``
     - Process tracer (T, S, ...) climatology
   * - ``ZNUDGING``
     - ``CLIMATOLOGY``
     - Nudging layer for sea level
   * - ``M2NUDGING``
     - ``CLIMATOLOGY``
     - Nudging layer for barotropic velocities
   * - ``M3NUDGING``
     - ``CLIMATOLOGY``
     - Nudging layer for baroclinic velocities
   * - ``TNUDGING``
     - ``CLIMATOLOGY``
     - Nudging layer for tracers
   * - ``ROBUST_DIAG``
     - ``CLIMATOLOGY``
     - Strong tracer nudging over the whole domain (diagnostic / relaxation simulations)
   * - ``FRC_BRY``
     - /
     - Process 1D/2D boundary forcing files
   * - ``Z_FRC_BRY``
     - ``FRC_BRY``
     - Open-boundary forcing for sea level
   * - ``M2_FRC_BRY``
     - ``FRC_BRY``
     - Open-boundary forcing for barotropic velocities
   * - ``M3_FRC_BRY``
     - ``FRC_BRY``
     - Open-boundary forcing for baroclinic velocities
   * - ``T_FRC_BRY``
     - ``FRC_BRY``
     - Open-boundary forcing for tracers

Surface Forcing
^^^^^^^^^^^^^^^

``BULK_FLUX`` computes air-sea fluxes from atmospheric variables (default: COARE3p0 with gustiness).
Without ``BULK_FLUX``, prescribed flux fields and ``QCORRECTION`` are used instead.

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``BULK_FLUX``
     - /
     - Bulk air-sea flux formulation
   * - ``BULK_ECUMEV0``
     - ``BULK_FLUX``
     - ECUME_v0 parameterization (mutually exclusive with other ``BULK_`` schemes)
   * - ``BULK_ECUMEV6``
     - ``BULK_FLUX``
     - ECUME_v6 parameterization (mutually exclusive with other ``BULK_`` schemes)
   * - ``BULK_WASP``
     - ``BULK_FLUX``
     - WASP parameterization (mutually exclusive with other ``BULK_`` schemes)
   * - ``BULK_GUSTINESS``
     - ``BULK_FLUX``
     - Add gustiness correction to wind speed
   * - ``BULK_LW``
     - ``BULK_FLUX``
     - Long-wave radiation feedback from model SST
   * - ``SST_SKIN``
     - ``BULK_FLUX``
     - Prognostic skin SST :cite:p:`zeng_prognostic_2005`
   * - ``ANA_DIURNAL_SW``
     - ``BULK_FLUX``
     - Analytical diurnal cycle of shortwave radiation (use only if forcing has no diurnal cycle)
   * - ``ONLINE``
     - ``BULK_FLUX``
     - Read native atm files and interpolate online to the CROCO grid (default: cubic)
   * - ``AROME``
     - ``ONLINE``
     - AROME high-resolution atmospheric model input
   * - ``ERA_ECMWF``
     - ``ONLINE``
     - ERA / ECMWF reanalysis input
   * - ``BULK_MONTH_1DIGIT``
     - ``ONLINE``
     - Use a single-digit month in online bulk forcing file names
   * - ``READ_PATM``
     - ``BULK_FLUX``
     - Read surface atmospheric pressure
   * - ``OBC_PATM``
     - ``READ_PATM``
     - Apply atmospheric pressure gradient at open boundaries
   * - ``ABL1D``
     - ``BULK_FLUX``
     - 1D ABL model (column model coupled to ocean); auto-activates ``BULK_FLUX``
   * - ``ANA_ABL_LSDATA``
     - ``ABL1D``
     - Analytical large-scale ABL data
   * - ``ANA_ABL_VGRID``
     - ``ABL1D``
     - Analytical ABL vertical grid
   * - ``STRESS_AT_RHO_POINTS``
     - ``ABL1D``
     - Compute surface stress at rho points (auto-derived)
   * - ``ABL_NUDGING``
     - ``ABL1D``
     - Nudge ABL towards large-scale data (auto-derived)
   * - ``ABL_NUDGING_DYN``
     - ``ABL1D``
     - Nudge dynamics (wind) (auto-derived)
   * - ``ABL_NUDGING_TRA``
     - ``ABL1D``
     - Nudge thermodynamics (temperature) (auto-derived)
   * - ``ABL_DYN_RESTORE_EQ``
     - ``ABL1D``
     - Restore ABL dynamics towards equilibrium
   * - ``ABL_NO_OCEAN_FEEDBACK``
     - ``ABL1D``
     - Suppress ocean SST feedback to the ABL (one-way ABL → ocean coupling, used in the KILPATRICK test case)
   * - ``QCORRECTION``
     - /
     - Linear bulk SST correction of heat flux (only used without ``BULK_FLUX``)
   * - ``SFLX_CORR``
     - /
     - Freshwater flux correction towards model SSS (only used without ``BULK_FLUX``)
   * - ``SFLX_CORR_COEF``
     - ``SFLX_CORR``
     - Prescribed correction coefficient (only used without ``BULK_FLUX``)
   * - ``SFLUX_CFB``
     - /
     - Current feedback on wind stress; if ``BULK_FLUX``
       additionally activates ``CFB_STRESS``/``CFB_WIND_TRA``
   * - ``SEA_ICE_NOFLUX``
     - /
     - Zero flux under sea ice
   * - ``RAIN_FLUX``
     - /
     - Add rain-induced E-P (evaporation minus precipitation) flux into the mass budget (requires ``SALINITY``)

Lateral Momentum Advection
^^^^^^^^^^^^^^^^^^^^^^^^^^

Choose exactly one horizontal advection scheme for momentum. Default (none defined): 3rd-order upstream (UP3).

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``UV_HADV_UP3``
     - /
     - 3rd-order upstream biased advection (default)
   * - ``UV_HADV_UP5``
     - /
     - 5th-order upstream biased advection
   * - ``UV_HADV_C2``
     - /
     - 2nd-order centred (use with explicit mixing)
   * - ``UV_HADV_C4``
     - /
     - 4th-order centred (use with explicit mixing)
   * - ``UV_HADV_C6``
     - /
     - 6th-order centred (use with explicit mixing)
   * - ``UV_HADV_WENO5``
     - /
     - 5th-order WENO quasi-monotone advection
   * - ``NO_M2_HADV_UP3``
     - /
     - Disable automatic UP3 advection for 2D (barotropic-only) runs (used in the SOLITON test case)

Lateral Momentum Mixing
^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``UV_VIS2``
     - /
     - Laplacian horizontal viscosity
   * - ``UV_VIS_SMAGO``
     - ``UV_VIS2``
     - Smagorinsky parameterization of viscosity (2D)
   * - ``UV_VIS4``
     - /
     - Bilaplacian horizontal viscosity
   * - ``UV_VIS_SMAGO_3D``
     - /
     - 3D Smagorinsky parameterization
   * - ``UV_MIX_GEO``
     - /
     - Mix momentum on geopotential (z) surfaces
   * - ``UV_MIX_S``
     - /
     - Mix momentum on iso-sigma surfaces

Vertical Momentum Advection
^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``UV_VADV_SPLINES``
     - /
     - Splines vertical advection for momentum (default)
   * - ``UV_VADV_WENO5``
     - /
     - WENO5 vertical advection for momentum
   * - ``UV_VADV_C2``
     - /
     - 2nd-order centered vertical advection for momentum

Vertical Velocity Advection (W)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Only relevant with NBQ or wave-resolving simulations. Set automatically by ``cppdefs_dev.h`` when ``UV_HADV_WENO5`` is defined.

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``W_HADV_WENO5``
     - /
     - 5th-order WENOZ horizontal advection for W (default)
   * - ``W_HADV_UP3``
     - /
     - 3rd-order upwind horizontal advection for W
   * - ``W_HADV_UP5``
     - /
     - 5th-order upwind horizontal advection for W
   * - ``W_HADV_C2``
     - /
     - 2nd-order centered horizontal advection for W
   * - ``W_HADV_C4``
     - /
     - 4th-order centered horizontal advection for W
   * - ``W_HADV_C6``
     - /
     - 6th-order centered horizontal advection for W
   * - ``W_VADV_WENO5``
     - /
     - 5th-order WENOZ vertical advection for W (default)
   * - ``W_VADV_SPLINES``
     - /
     - Splines vertical advection for W
   * - ``W_VADV_C2``
     - /
     - 2nd-order centered vertical advection for W

Lateral Tracer Advection
^^^^^^^^^^^^^^^^^^^^^^^^

Choose exactly one horizontal advection scheme for tracers.

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``TS_HADV_UP3``
     - /
     - 3rd-order upstream biased advection
   * - ``TS_HADV_RSUP3``
     - /
     - Rotated split 3rd-order upstream biased (recommended)
   * - ``TS_HADV_RSUP5``
     - /
     - Rotated split 5th-order upstream biased, reduced dispersion/diffusion
   * - ``TS_HADV_UP5``
     - /
     - 5th-order upstream biased advection
   * - ``TS_HADV_C4``
     - /
     - 4th-order centred advection
   * - ``TS_HADV_C6``
     - /
     - 6th-order centred advection
   * - ``TS_HADV_WENO5``
     - /
     - 5th-order WENOZ quasi-monotone for all tracers
   * - ``BIO_HADV_WENO5``
     - /
     - 5th-order WENOZ for passive/biology/sediment tracers only (auto-set when ``PASSIVE_TRACER``, ``BIOLOGY``, ``SEDIMENT`` or ``MUSTANG`` is defined)

Lateral Tracer Mixing
^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``TS_DIF2``
     - /
     - Laplacian horizontal diffusion of tracers
   * - ``TS_DIF4``
     - /
     - Bilaplacian horizontal diffusion of tracers
   * - ``TS_MIX_ISO``
     - /
     - Mix along isopycnal (isoneutral) surfaces
   * - ``TS_MIX_GEO``
     - /
     - Mix along geopotential (z) surfaces
   * - ``TS_MIX_S``
     - /
     - Mix along iso-sigma surfaces
   * - ``TS_MIX_IMP``
     - /
     - Stabilizing correction for rotated diffusion (use with ``TS_MIX_ISO`` or ``TS_MIX_GEO``)

Vertical Tracer Advection
^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``TS_VADV_SPLINES``
     - /
     - Splines vertical advection for tracers (default)
   * - ``TS_VADV_WENO5``
     - /
     - WENO5 vertical advection for tracers
   * - ``TS_VADV_C2``
     - /
     - 2nd-order centered vertical advection for tracers

Semi-Implicit Vertical Advection
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``VADV_ADAPT_IMP``
     - /
     - Adaptive semi-implicit vertical advection
   * - ``VADV_ADAPT_PRED``
     - ``VADV_ADAPT_IMP``
     - Apply the adaptive semi-implicit scheme to both the predictor and corrector steps (default: corrector step only)

Sponge Layers
^^^^^^^^^^^^^

Enhance viscosity and diffusivity near open boundaries to damp spurious reflections.

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``SPONGE``
     - /
     - Sponge layers near lateral open boundaries
   * - ``NO_SPONGE_GRID``
     - ``SPONGE``
     - Disable reading sponge coefficients from the grid file (use analytical values, used for INNERSHELF)
   * - ``SPONGE_GRID``
     - ``SPONGE``
     - Read sponge width/value from the grid file (auto-derived: on by default unless ``NO_SPONGE_GRID`` is set)
   * - ``SPONGE_DIF2``
     - ``SPONGE``
     - Enhanced tracer diffusivity in the sponge layer (auto-derived, on by default)
   * - ``SPONGE_VIS2``
     - ``SPONGE``
     - Enhanced momentum viscosity in the sponge layer (auto-derived, on by default)
   * - ``SPONGE_SED``
     - ``SPONGE``
     - Enhanced sediment diffusivity in the sponge layer (auto-derived when ``SEDIMENT`` is defined)

Bottom Stress
^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``LIMIT_BSTRESS``
     - /
     - Limit bottom stress to prevent negative transport (auto-derived: on by default, unless
       ``NO_LIMIT_BSTRESS`` or ``BSTRESS_FAST`` is set; mutually exclusive with ``BSTRESS_FAST``)
   * - ``NO_LIMIT_BSTRESS``
     - /
     - Disable the bottom stress limiter (overrides ``LIMIT_BSTRESS`` default, used for INNERSHELF)

   * - ``BSTRESS_FAST``
     - /
     - Compute bottom stress at 3D fast (baroclinic) time steps; also auto-activates ``M3FAST``
       (and thus ``SOLVE3D``, ``M2FILTER_NONE``) and disables ``LIMIT_BSTRESS``

Vertical Mixing
^^^^^^^^^^^^^^^

Choose exactly one of ``LMD_MIXING`` or ``GLS_MIXING`` (or neither for analytical mixing).

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``BODYFORCE``
     - /
     - Apply surface and bottom stresses as body forces instead of boundary conditions
   * - ``ANA_VMIX``
     - /
     - Analytical viscosity/diffusivity (no TKE scheme)
   * - ``LMD_MIXING``
     - /
     - KPP: Large-McWilliams-Doney turbulence closure
   * - ``LMD_SKPP``
     - ``LMD_MIXING``
     - KPP surface boundary layer mixing
   * - ``LMD_BKPP``
     - ``LMD_MIXING``
     - KPP bottom boundary layer mixing
   * - ``LMD_RIMIX``
     - ``LMD_MIXING``
     - Shear-instability interior mixing
   * - ``LMD_CONVEC``
     - ``LMD_MIXING``
     - Convective adjustment interior mixing
   * - ``LMD_NONLOCAL``
     - ``LMD_MIXING``
     - Nonlocal (counter-gradient) transport in SKPP
   * - ``LMD_DDMIX``
     - ``LMD_MIXING``
     - Double-diffusion interior mixing
   * - ``LMD_LANGMUIR``
     - ``LMD_MIXING``
     - Langmuir-cell parameterization
   * - ``GLS_MIXING``
     - /
     - Generic Length Scale turbulence scheme
   * - ``GLS_MIXING_3D``
     - ``GLS_MIXING``
     - Full 3D GLS (vs. columnar 1D version); auto-activates ``GLS_MIXING`` (and
       ``UV_VIS2``/``VIS_COEF_3D``, disables ``TS_DIF2``/``DIF_COEF_3D``) 
   * - ``GLS_KOMEGA``
     - ``GLS_MIXING``
     - K-omega closure (choose one of the two GLS closures below; K-epsilon is the default if neither is defined)
   * - ``GLS_KEPSILON``
     - ``GLS_MIXING``
     - K-epsilon closure (default GLS closure)
   * - ``GLS_COASTAL_ROUGHNESS``
     - ``GLS_MIXING``
     - Enhanced bottom roughness near coastal boundaries

Stability function for the GLS closure (choose one; ``CANUTO_A`` is the default):

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``CANUTO_A``
     - ``GLS_MIXING``
     - Canuto et al. (2001) stability function, version A (default)
   * - ``CANUTO_B``
     - ``GLS_MIXING``
     - Canuto et al. (2001) stability function, version B
   * - ``GibLau_78``
     - ``GLS_MIXING``
     - Gibson & Launder (1978) stability function
   * - ``MelYam_82``
     - ``GLS_MIXING``
     - Mellor & Yamada (1982) stability function
   * - ``KanCla_94``
     - ``GLS_MIXING``
     - Kantha & Clayson (1994) stability function
   * - ``Luyten_96``
     - ``GLS_MIXING``
     - Luyten et al. (1996) stability function
   * - ``Cheng_02``
     - ``GLS_MIXING``
     - Cheng et al. (2002) stability function

Wave-Current Interactions
^^^^^^^^^^^^^^^^^^^^^^^^^

Wave forcing source (choose one; also used with ``BBL`` or ``MUSTANG`` independently of ``MRL_WCI``):

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``WAVE_OFFLINE``
     - /
     - Read pre-computed wave fields from a file (default when ``MRL_WCI`` is active without
       another source; also force-undefines ``WAVE_ROLLER`` in that auto-default case)
   * - ``ANA_WWAVE``
     - /
     - Analytical (constant) wave forcing (Hs, Tp, Dir)
   * - ``WKB_WWAVE``
     - /
     - Internal WKB spectral wave model
   * - ``WKB_OBC_NORTH``
     - ``WKB_WWAVE``
     - WKB open boundary – north side
   * - ``WKB_OBC_SOUTH``
     - ``WKB_WWAVE``
     - WKB open boundary – south side
   * - ``WKB_OBC_WEST``
     - ``WKB_WWAVE``
     - WKB open boundary – west side
   * - ``WKB_OBC_EAST``
     - ``WKB_WWAVE``
     - WKB open boundary – east side
   * - ``WAVE_ROLLER``
     - ``WKB_WWAVE``
     - Wave roller model
   * - ``WAVE_FRICTION``
     - ``WKB_WWAVE``
     - Bottom friction
   * - ``ANA_BRY_WKB``
     - ``WKB_WWAVE``
     - Analytical wave boundary forcing
   * - ``WKB_SHORELIKE_BRY``
     - ``WKB_WWAVE``
     - Shorelike (zero-energy) inner boundary condition for WKB
   * - ``WKB_ADD_DIFF``
     - ``WKB_WWAVE``
     - Extra WKB diffusion term (auto-derived: always defined when ``WKB_WWAVE`` is active)
   * - ``WKB_ADD_DIFFRACTION``
     - ``WKB_WWAVE``
     - Wave diffraction term (auto-derived: always defined when ``WKB_WWAVE`` is active)
   * - ``WKB_KZ_FILTER``
     - ``WKB_WWAVE``
     - Vertical-diffusivity filter for WKB (force-undefined when ``WKB_WWAVE`` and ``MRL_CEW``
       are both active)
   * - ``WKB_TIME_FILTER``
     - ``WKB_WWAVE``
     - Time filter for WKB (force-undefined when ``WKB_WWAVE`` and ``MRL_CEW`` are both active)
   * - ``WAVE_IO``
     - /
     - Enable wave-field NetCDF I/O (auto-derived: defined when any of ``WKB_WWAVE``,
       ``OW_COUPLING``, ``ANA_WWAVE``, or (``WAVE_OFFLINE`` and ``MRL_WCI``) is active)

Wave breaking parameterization (used with ``MRL_WCI`` or ``WKB_WWAVE``; choose one):

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``WAVE_BREAK_CT93``
     - /
     - :cite:t:`thornton_transformation_1983` wave breaking (default)
   * - ``WAVE_BREAK_TG86``
     - /
     - :cite:t:`church_effects_1993` wave breaking
   * - ``WAVE_BREAK_TG86A``
     - /
     - Alternate Church-Thornton formulation
   * - ``WAVE_BREAK_R93``
     - /
     - Roelvink (1993) wave breaking formulation
   * - ``WAVE_BREAK_BJ78``
     - /
     - Battjes & Janssen (1978) wave breaking formulation

Wave-current interaction model:

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``MRL_WCI``
     - /
     - Wave-Current Interaction model (Mellor-type)
   * - ``STOKES_DRIFT``
     - ``MRL_WCI``
     - Stokes drift (auto-derived: always defined when ``MRL_WCI`` is active)
   * - ``MRL_CEW``
     - ``MRL_WCI``
     - Wave-driven longshore current energetics
   * - ``WAVE_STREAMING``
     - ``MRL_WCI``
     - Bottom wave streaming (wave-induced current)
   * - ``WAVE_RAMP``
     - ``MRL_WCI``
     - Ramp wave forcing at start
   * - ``WAVE_DRY``
     - ``MRL_WCI``
     - Suppress wave forcing in cells shallower than ``D_wavedry`` (requires ``WET_DRY``)

Wave Maker
^^^^^^^^^^

Wave-resolving internal wave generation (ideal cases, e.g. SANDBAR, SWASH, RIP).

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``WAVE_MAKER``
     - /
     - Wave-maker boundary source
   * - ``WAVE_MAKER_JONSWAP``
     - ``WAVE_MAKER``
     - JONSWAP spectrum input (auto-defines ``WAVE_MAKER_SPECTRUM``; also the default chosen if
       ``WAVE_MAKER_SPECTRUM`` is set directly without picking JONSWAP or GAUSSIAN)
   * - ``WAVE_MAKER_GAUSSIAN``
     - ``WAVE_MAKER``
     - Gaussian spectrum input (auto-defines ``WAVE_MAKER_SPECTRUM``)
   * - ``WAVE_MAKER_SPECTRUM``
     - ``WAVE_MAKER``
     - Multi-frequency spectrum input (auto-derived from ``WAVE_MAKER_JONSWAP`` or
       ``WAVE_MAKER_GAUSSIAN``; can also be set directly, in which case ``WAVE_MAKER_JONSWAP``
       is force-defaulted in; if none of these three is set, ``WAVE_MAKER`` falls back to
       ``STOKES_WAVES``)
   * - ``WAVE_MAKER_BICHROMATIC``
     - ``WAVE_MAKER``
     - Bichromatic (two-frequency) wave input (e.g. SWASH GLOBEX B2/B3)
   * - ``WAVE_MAKER_DSPREAD``
     - ``WAVE_MAKER``
     - Directional spreading
   * - ``WAVE_MAKER_DSPREAD_PER``
     - ``WAVE_MAKER_DSPREAD``
     - Corrects wave direction for N/S periodicity (auto-derived: defined when
       ``WAVE_MAKER_DSPREAD`` and ``NS_PERIODIC`` are both active)
   * - ``STOKES_WAVES``
     - ``WAVE_MAKER``
     - Monochromatic Stokes-wave maker (auto-derived: defined when ``WAVE_MAKER`` is active but
       none of ``WAVE_MAKER_JONSWAP``, ``WAVE_MAKER_GAUSSIAN`` or ``WAVE_MAKER_SPECTRUM`` is
       chosen)
   * - ``WAVE_MAKER_INTERNAL``
     - /
     - Internal (immersed) wave maker

Bottom Forcing
^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``ANA_BSFLUX``
     - /
     - Analytical bottom salinity flux (typically 0)
   * - ``ANA_BTFLUX``
     - /
     - Analytical bottom temperature flux (typically 0)

Analytical Forcing
^^^^^^^^^^^^^^^^^^

Use these keys when running test cases without external NetCDF files. Each ``ANA_`` key replaces a file read with an inline Fortran function.

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``ANA_GRID``
     - /
     - Analytical grid (no grid NetCDF file)
   * - ``ANA_INITIAL``
     - /
     - Analytical initial conditions
   * - ``ANA_BRY``
     - /
     - Analytical open boundary conditions
   * - ``ANA_SSH``
     - /
     - Analytical sea level (replaces ``ZCLIMATOLOGY``)
   * - ``ANA_M2CLIMA``
     - /
     - Analytical barotropic velocity climatology
   * - ``ANA_M3CLIMA``
     - /
     - Analytical baroclinic velocity climatology
   * - ``ANA_TCLIMA``
     - /
     - Analytical tracer climatology
   * - ``ANA_SMFLUX``
     - /
     - Analytical surface momentum (wind) flux
   * - ``ANA_SRFLUX``
     - /
     - Analytical shortwave radiation flux
   * - ``ANA_STFLUX``
     - /
     - Analytical surface heat flux
   * - ``ANA_SSFLUX``
     - /
     - Analytical surface salinity flux
   * - ``ANA_SST``
     - /
     - Analytical SST (for ``QCORRECTION``)
   * - ``ANA_TIDES``
     - /
     - Analytical tidal forcing (RIP / TIDAL_FLAT)
   * - ``ANA_JET``
     - /
     - Analytical jet initial condition (JET case)
   * - ``ANA_MORPHODYN``
     - /
     - Analytical morphodynamic forcing
   * - ``ANA_PSOURCE``
     - /
     - Analytical vertical profiles for point sources

Point Sources — Rivers
^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``PSOURCE``
     - /
     - River / point-source mass and tracer input
   * - ``PSOURCE_NCFILE``
     - /
     - Read time-varying river transports from NetCDF
   * - ``PSOURCE_NCFILE_TS``
     - ``PSOURCE_NCFILE``
     - Read time-varying river concentrations from NetCDF
   * - ``PSOURCE_MASS``
     - /
     - Inject river as vertical volume flux at rho points (instead of flux through u,v faces);
       mutually exclusive with ``PSOURCE`` (auto-undefines it)

Input / Output
^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``AVERAGES``
     - /
     - Time-averaged output fields
   * - ``AVERAGES_K``
     - /
     - Time-averaged vertical mixing fields
   * - ``OUTPUTS_SURFACE``
     - /
     - Surface-only output snapshot fields
   * - ``HOURLY_VELOCITIES``
     - /
     - Additional hourly velocity output

Restart
^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``EXACT_RESTART``
     - /
     - Write extra fields for exact bit-reproducible restart

Diagnostics
^^^^^^^^^^^

Budget diagnostics for tracers, momentum, vorticity, energy, etc.

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``DO_NOT_OVERWRITE``
     - /
     - Keep existing diagnostic files (append mode)
   * - ``RESTART_DIAGS``
     - /
     - Restart diagnostic accumulation from file
   * - ``DIAGNOSTICS_TS``
     - /
     - Tracer equation budget terms
   * - ``DIAGNOSTICS_TS_ADV``
     - ``DIAGNOSTICS_TS``
     - Use advective (flux) formulation
   * - ``DIAGNOSTICS_TS_MLD``
     - ``DIAGNOSTICS_TS``
     - Integrate budgets over the mixed layer
   * - ``DIAGNOSTICS_TS_MLD_DENS``
     - ``DIAGNOSTICS_TS_MLD``
     - Use density criterion for MLD
   * - ``DIAGNOSTICS_TSVAR``
     - /
     - Tracer variance budget (auto-activates ``DIAGNOSTICS_TS`` and ``DIAGNOSTICS_TS_ADV``)
   * - ``DIAGNOSTICS_UV``
     - /
     - Momentum equation budget terms
   * - ``DIAGNOSTICS_VRT``
     - /
     - Depth-mean vorticity budget
   * - ``DIAGNOSTICS_KE``
     - /
     - Kinetic energy budget
   * - ``DIAGNOSTICS_BARO``
     - /
     - Barotropic kinetic energy
   * - ``DIAGNOSTICS_PV``
     - /
     - Potential vorticity budget
   * - ``DIAGNOSTICS_DISS``
     - /
     - Dissipation (auto-activates ``DIAGNOSTICS_PV``)
   * - ``DIAGNOSTICS_EDDY``
     - /
     - Reynolds-stress eddy terms

Biology
^^^^^^^

Exactly one biogeochemical model must be chosen when ``BIOLOGY`` is defined.

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``BIOLOGY``
     - /
     - Biogeochemical modeling
   * - ``PISCES``
     - ``BIOLOGY``
     - 24-component PISCES biogeochemical model
   * - ``DIURNAL_INPUT_SRFLX``
     - ``PISCES``
     - Diurnal cycle modulation of shortwave input
   * - ``key_pisces``
     - ``PISCES``
     - Activates PISCES code (auto-derived)
   * - ``key_ligand``
     - ``PISCES``
     - Include ligand cycling (auto-derived)
   * - ``key_pisces_quota``
     - ``PISCES``
     - Quota-based nutrient model
   * - ``key_pisces_npzd``
     - ``PISCES``
     - Simplified NPZD-PISCES variant
   * - ``key_sediment``
     - ``PISCES``
     - PISCES sediment module
   * - ``BIO_NChlPZD``
     - ``BIOLOGY``
     - 5-component NPZD model
   * - ``OXYGEN``
     - ``BIO_NChlPZD``
     - Oxygen tracer
   * - ``BIO_N2ChlPZD2``
     - ``BIOLOGY``
     - 7-component NPZD model
   * - ``BIO_BioEBUS``
     - ``BIOLOGY``
     - 12-component NPZD model (EBUS-oriented)
   * - ``NITROUS_OXIDE``
     - ``BIO_BioEBUS``
     - N2O tracer
   * - ``DIAGNOSTICS_BIO``
     - ``BIOLOGY``
     - Store biological flux diagnostics; force-undefined under ``PISCES`` when ``XIOS`` is
       also defined
   * - ``key_trc_diaadd``
     - ``DIAGNOSTICS_BIO``
     - Additional PISCES tracer diagnostics (auto-derived from ``DIAGNOSTICS_BIO``, requires
       ``PISCES``; also force-undefined under ``PISCES``+``XIOS``)

Stations Output
^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``STATIONS``
     - /
     - High-frequency output at fixed station points
   * - ``ALL_SIGMA``
     - ``STATIONS``
     - Output all sigma levels at stations

USGS Sediment Model
^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``SEDIMENT``
     - /
     - USGS sediment transport model
   * - ``SUSPLOAD``
     - ``SEDIMENT``
     - Suspended load transport
   * - ``BEDLOAD``
     - ``SEDIMENT``
     - Bedload transport

Bedload transport formula (choose one; default is ``BEDLOAD_VANDERA`` with wave forcing,
``BEDLOAD_WULIN`` otherwise):

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``BEDLOAD_VANDERA``
     - ``BEDLOAD``
     - Van der A formulation
   * - ``BEDLOAD_MPM``
     - ``BEDLOAD``
     - Meyer-Peter-Muller formulation :cite:p:`meyer_1948`
   * - ``BEDLOAD_WULIN``
     - ``BEDLOAD``
     - Wu & Lin formulation :cite:p:`wu_nonuniform_2014`
   * - ``BEDLOAD_MARIEU``
     - ``BEDLOAD``
     - Marieu formulation

Bedload interpolation scheme (choose one; ``BEDLOAD_UP1`` is the default):

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``BEDLOAD_UP1``
     - ``BEDLOAD``
     - 1st-order upwind interpolation (default)
   * - ``BEDLOAD_UP5``
     - ``BEDLOAD``
     - 5th-order upwind interpolation
   * - ``BEDLOAD_WENO5``
     - ``BEDLOAD``
     - 5th-order WENO interpolation

Avalanching (slope) scheme (choose one; ``SLOPE_LESSER`` is the default):

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``SLOPE_LESSER``
     - ``BEDLOAD``
     - Avalanching formulation :cite:p:`lesser_development_2004` (default)
   * - ``SLOPE_NEMETH``
     - ``BEDLOAD``
     - Avalanching: Nemeth et al. (2006)
   * - ``SLOPE_KIRWAN``
     - ``BEDLOAD``
     - Avalanching: Kirwan formulation
   * - ``MORPHODYN``
     - ``SEDIMENT``
     - Morphodynamics (bed evolution)
   * - ``ANA_SEDIMENT``
     - ``SEDIMENT``
     - Analytical sediment ripple and bed parameters
   * - ``ANA_BPFLUX``
     - ``SEDIMENT``
     - Analytical kinematic bottom flux of sediment
   * - ``COHESIVE_BED``
     - ``SEDIMENT``
     - Purely cohesive (mud) bed
   * - ``MIXED_BED``
     - ``SEDIMENT``
     - Mixed cohesive/non-cohesive bed
   * - ``SED_FLOCS``
     - ``SEDIMENT``
     - Flocculation of cohesive particles (requires ``COHESIVE_BED`` or ``MIXED_BED``)
   * - ``SED_DEFLOC``
     - ``SEDIMENT``
     - De-flocculation process
   * - ``FLOC_TURB_DISS``
     - ``SEDIMENT``
     - Turbulent dissipation of flocs
   * - ``FLOC_BBL_DISS``
     - ``SEDIMENT``
     - BBL dissipation of flocs
   * - ``SED_TAU_CD_CONST``
     - ``SEDIMENT``
     - Constant drag coefficient for bed stress
   * - ``TAU_CRIT_WULIN``
     - ``SEDIMENT``
     - Wu & Lin critical shear stress formulation
   * - ``SED_DENS``
     - ``SEDIMENT``
     - Activate the effect of suspended sediment on the density

Other sediment relative key :

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``NO_BSTRESS_UPWIND``
     - ``SEDIMENT`` && ``BEDLOAD``
     - Disable the upwind bottom-stress scheme in sediment transport; only has an effect with
       ``BEDLOAD`` defined and ``BEDLOAD_VANDERA`` undefined 

MUSTANG Sediment Model
^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``MUSTANG``
     - /
     - MUSTANG sediment dynamics model 
       (auto-activates ``SUBSTANCE``, ``USE_CALENDAR``, ``TEMPERATURE``, 
       ``SALINITY``, ``key_noTSdiss_insed`` and ``key_nofluxwat_IWS``; 
       force-undefines ``SEDIMENT`` — mutually exclusive with the USGS SEDIMENT model)
   * - ``key_noTSdiss_insed``
     - ``MUSTANG``
     - Temperature, salinity and other dissolved variables are not computed in the sediment: they keep constant values and no dissolved-variable fluxes are exchanged between water and sediment (auto-derived)
   * - ``key_nofluxwat_IWS``
     - ``MUSTANG``
     - No water flux exchange between water and sediment (recommended together with ``key_noTSdiss_insed``; auto-derived)
   * - ``key_MUSTANG_V2``
     - ``MUSTANG``
     - MUSTANG version 2 (without this key, version 1 is used)
   * - ``MORPHODYN``
     - ``MUSTANG``
     - Morphodynamics (bed evolution)
   * - ``SED_DENS``
     - ``MUSTANG``
     - Activate the effect of suspended sediment on the density

Bottom Boundary Layer (BBL) Options
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - CPP key
     - Requires
     - Description
   * - ``BBL``
     - /
     - Bottom Boundary Layer parameterization
   * - ``BBL_BREAKING_STIR``
     - ``BBL`` + ``MRL_WCI``
     - Wave breaking stirring in BBL (has no effect without ``MRL_WCI`` — guarded by
       ``#if defined MRL_WCI && defined BBL_BREAKING_STIR`` in bbl.F)
   * - ``COASTAL_BSTRESS_TKE``
     - ``BBL`` + ``SEDIMENT`` + ``GLS_MIXING``
     - Inject wave-breaking TKE into the BBL bottom-stress computation (only active inside the
       ``SEDIMENT`` skin-stress block of get_vbc.F)
   * - ``ANA_BSEDIM``
     - ``BBL``
     - Analytical bed parameters (when SEDIMENT not defined)
   * - ``ANA_WWAVE``
     - ``BBL``
     - See Wave-Current Interactions above (auto-defined as the BBL wave-forcing default when
       none of ``OW_COUPLING``, ``WAVE_OFFLINE`` or ``WKB_WWAVE`` is defined)
   * - ``Z0_BL``
     - ``BBL`` + ``SEDIMENT``
     - Bedload roughness for ripple predictor
   * - ``Z0_RIP``
     - ``Z0_BL``
     - Bedform (ripple) roughness for sandy beds (auto-derived from ``Z0_BL``)

