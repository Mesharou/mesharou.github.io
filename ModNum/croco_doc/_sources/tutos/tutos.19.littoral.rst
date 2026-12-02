Littoral tutorial
=================

.. note:: This configuration is based on :ref:`rip_current` test case

The aim of this tutorial is to investigate gradually the capability of 
CROCO to deal with the nearshore dynamics. It is built on some test-cases 
that are packaged within the CROCO release and will be analyzed. 
The various aspects that will be adressed are the following :

* Compute a test-case,
* Select wave-averaged or wave-resolving options
* Modify a test-case (including a new bathymetry, modifying the forcings, ...),
* Use of the CROCO embedded WKB wave model,
* Use Bottom Boundary Layer formulation under combined waves and currents,
* Account for the sediment compartment,
* Analyze bed evolution (morphodynamics).

The tutorial is based on the :ref:`rip_current`, :ref:`sandbar`, :ref:`shoreface`
test cases. For a description of the wave-averaged equations and 
WKB wave model see :ref:`wci`. 

For wave-resolving simulations, we refer to :ref:`swash` and :ref:`sandbar` (2DV) 
and :ref:`flashrip` (3D) test cases, although, with the right choice of options, 
:ref:`rip_current` can also produce nearshore currents due to individual 
short-crested waves. In this case, :ref:`nbq` are needed, as well as an offshore 
:ref:`wavemaker`.

**Background:**

Rip currents are strong, seaward flows forced by longshore variation of the 
wave-induced momentum flux. They are responsible for the recirculation of water 
accumulated at a beach by a weaker and broader shoreward flow due to Stokes drift.
There are two main types of rip currents: channeled (bathymetric) and transient 
(flash) rip currents.
Channeled rip currents are the most commonly studied (:cite:`marchesiello_tridimensional_2015`).
Flash rips are purely wave-induced processes that can occur on uniform bathymetry 
along the coast. Over the last decade, the process of generating flash rips by 
short-crested waves (Peregrine process) has become the current 
consensus in the nearshore community (:cite:`marchesiello_tridimensional_2021`).

**RIP test case:**

Here, we consider channeled rip currents, i.e., longshore variation of the 
wave-induced momentum flux due to 
breaking at barred bottom topography with an imposed longshore perturbation, 
as in :cite:t:`yu_effects_2003` or :cite:t:`weir_vortex_2011`. The basin is 
rectangular (768 m by 768 m) and the topography is constant over time and based 
on field surveys at Duck, North Carolina. Shore-normal, monochoromatic waves 
(1m, 10s) are imposed at the offshore boundary and propagate through the WKB 
wave model coupled with the 3D circulation model :cite:p:`uchiyama_wavecurrent_2010`. 
The domain is periodic in the alongshore direction. We assume that the nearshore 
boundary is reflectionless, and there is no net outflow at the offshore boundary.

The tutorial starts by implementing and running the :ref:`rip_current` 
test case. It can be activated with the cpp key RIP that can be followed 
throughout the source code to gather the main informations about the setup. 
The following figure from :cite:t:`yu_effects_2003` shows what the 
bathymetry looks like.

.. figure:: ./figures/tuto_littoral_bathy.png
    :width: 500px
    :align: center
    :height: 400px
    :alt: alternate text
    :figclass: align-center



Answer the basic following questions in order to charaterize the set up: 

* what is that analytical formulation of the topography, the basin size, the resolution 
* characterize the wave forcing
* what are the interaction between wave and currents
* what is the formulation of the drag coefficient

**Related Test-cases:**

Test-cases that are related to the littoral dynamics are listed below. Each test case is defined by its own setup files (cppdefs_<CASE>.h, param_<CASE>.h and croco_<CASE>.nml) located in its TEST_CASES/RIP/ subdirectory. 

================= ====================================================================
RIP               Idealized Duck Beach with 3D topography (default).  
BISCA             Semi-realistic Biscarosse Beach (needs input files)
RIP_TOPO_2D       Idealized Duck with longshore uniform topography
GRANDPOPO         Idealized longshore uniform terraced beach (Grand Popo, Benin)
================= ====================================================================


**Related CPP options:**

Cpp related options that are used in the RIP test-cases are listed below:

================= ====================================================================
ANA_TIDES         Adds idealized tidal variations
WAVE_MAKER & NBQ  Wave resolving rather than wave-averaged case (#undef MRL_WCI)
================= ====================================================================

**CPP options:**

**BISCA test case:**
::
    
    # undef  OPENMP
    # undef  MPI
    # define SOLVE3D
    # define NEW_S_COORD
    # define UV_ADV
    # undef  NBQ
    # ifdef NBQ
    #  define NBQ_PRECISE
    #  define WAVE_MAKER
    #  define WAVE_MAKER_SPECTRUM
    #  define WAVE_MAKER_DSPREAD
    #  define UV_HADV_WENO5
    #  define UV_VADV_WENO5
    #  define W_HADV_WENO5
    #  define W_VADV_WENO5
    #  define GLS_MIXING_3D
    #  define GLS_KOMEGA
    #  undef  MRL_WCI
    #  define OBC_SPECIFIED_WEST
    #  define FRC_BRY
    #  define ANA_BRY
    #  define Z_FRC_BRY
    #  define M2_FRC_BRY
    #  define M3_FRC_BRY
    #  define T_FRC_BRY
    #  define AVERAGES
    #  define AVERAGES_K
    # else
    #  define UV_VIS2
    #  define UV_VIS_SMAGO
    #  define LMD_MIXING
    #  define LMD_SKPP
    #  define LMD_BKPP
    #  define MRL_WCI
    # endif
    # ifdef MRL_WCI
    #  define WKB_WWAVE
    #  define WKB_OBC_WEST
    #  define WAVE_ROLLER
    #  define WAVE_FRICTION
    #  define WAVE_STREAMING
    #  define MRL_CEW
    # else
    #  define WAVE_MAKER_JONSWAP
    #  undef  WAVE_MAKER_GAUSSIAN
    # endif
    # define ANA_INITIAL
    # define ANA_SMFLUX
    # define ANA_STFLUX
    # define ANA_SSFLUX
    # define ANA_SRFLUX
    # define ANA_SST
    # define ANA_BTFLUX
    # define OBC_WEST
    # define OBC_NORTH
    # define OBC_SOUTH
    # define SPONGE
    # define WET_DRY
    # define BBL
    # undef SEDIMENT
    # ifdef SEDIMENT
    #  define SUSPLOAD
    #  define BEDLOAD
    #  undef  MORPHODYN
    # endif
    # undef  DIAGNOSTICS_UV
    # define PGF_BASIC_JACOBIAN

**GRANDPOPO test case:**
::

    # undef  OPENMP
    # undef  MPI
    # define SOLVE3D
    # define NEW_S_COORD
    # define UV_ADV
    # undef  NBQ
    # ifdef NBQ
    #  define NBQ_PRECISE
    #  define WAVE_MAKER
    #  define WAVE_MAKER_SPECTRUM
    #  define WAVE_MAKER_DSPREAD
    #  define UV_HADV_WENO5
    #  define UV_VADV_WENO5
    #  define W_HADV_WENO5
    #  define W_VADV_WENO5
    #  define GLS_MIXING_3D
    #  define GLS_KOMEGA
    #  undef  MRL_WCI
    #  define OBC_SPECIFIED_WEST
    #  define FRC_BRY
    #  define ANA_BRY
    #  define Z_FRC_BRY
    #  define M2_FRC_BRY
    #  define M3_FRC_BRY
    #  define T_FRC_BRY
    #  define AVERAGES
    #  define AVERAGES_K
    # else
    #  define UV_VIS2
    #  define UV_VIS_SMAGO
    #  define LMD_MIXING
    #  define LMD_SKPP
    #  define LMD_BKPP
    #  define MRL_WCI
    # endif
    # ifdef MRL_WCI
    #  define WKB_WWAVE
    #  define WKB_OBC_WEST
    #  define WAVE_ROLLER
    #  define WAVE_FRICTION
    #  define WAVE_STREAMING
    #  define MRL_CEW
    #  define ANA_BRY_WKB
    # else
    #  define WAVE_MAKER_JONSWAP
    #  undef  WAVE_MAKER_GAUSSIAN
    # endif
    # define ANA_GRID
    # define ANA_INITIAL
    # define ANA_SMFLUX
    # define ANA_STFLUX
    # define ANA_SSFLUX
    # define ANA_SRFLUX
    # define ANA_SST
    # define ANA_BTFLUX
    # define OBC_WEST
    # define SPONGE
    # define WET_DRY
    # define NS_PERIODIC
    # undef SEDIMENT
    # ifdef SEDIMENT
    #  define SUSPLOAD
    #  define BEDLOAD
    #  undef  MORPHODYN
    # endif
    # undef  DIAGNOSTICS_UV
    # define PGF_BASIC_JACOBIAN

**RIP TOPO 2D test case:**
::

    # undef  OPENMP
    # undef  MPI
    # define SOLVE3D
    # define NEW_S_COORD
    # define UV_ADV
    # undef  NBQ
    # ifdef NBQ
    #  define NBQ_PRECISE
    #  define WAVE_MAKER
    #  define WAVE_MAKER_SPECTRUM
    #  define WAVE_MAKER_DSPREAD
    #  define UV_HADV_WENO5
    #  define UV_VADV_WENO5
    #  define W_HADV_WENO5
    #  define W_VADV_WENO5
    #  define GLS_MIXING_3D
    #  define GLS_KOMEGA
    #  undef  MRL_WCI
    #  define OBC_SPECIFIED_WEST
    #  define FRC_BRY
    #  define ANA_BRY
    #  define Z_FRC_BRY
    #  define M2_FRC_BRY
    #  define M3_FRC_BRY
    #  define T_FRC_BRY
    #  define AVERAGES
    #  define AVERAGES_K
    # else
    #  define UV_VIS2
    #  define UV_VIS_SMAGO
    #  define LMD_MIXING
    #  define LMD_SKPP
    #  define LMD_BKPP
    #  define MRL_WCI
    # endif
    # ifdef MRL_WCI
    #  define WKB_WWAVE
    #  define WKB_OBC_WEST
    #  define WAVE_ROLLER
    #  define WAVE_FRICTION
    #  define WAVE_STREAMING
    #  define MRL_CEW
    #  define WAVE_RAMP
    #  define ANA_BRY_WKB
    # else
    #  define WAVE_MAKER_JONSWAP
    #  undef  WAVE_MAKER_GAUSSIAN
    # endif
    # define ANA_GRID
    # define ANA_INITIAL
    # define ANA_SMFLUX
    # define ANA_STFLUX
    # define ANA_SSFLUX
    # define ANA_SRFLUX
    # define ANA_SST
    # define ANA_BTFLUX
    # define OBC_WEST
    # define SPONGE
    # define WET_DRY
    # define NS_PERIODIC
    # undef SEDIMENT
    # ifdef SEDIMENT
    #  define SUSPLOAD
    #  define BEDLOAD
    #  undef  MORPHODYN
    # endif
    # undef  DIAGNOSTICS_UV
    # define PGF_BASIC_JACOBIAN

**RIP test case:**
::
    
    # undef  OPENMP
    # undef  MPI
    # define SOLVE3D
    # define NEW_S_COORD
    # define UV_ADV
    # undef  NBQ
    # ifdef NBQ
    #  define NBQ_PRECISE
    #  define WAVE_MAKER
    #  define WAVE_MAKER_SPECTRUM
    #  define WAVE_MAKER_DSPREAD
    #  define UV_HADV_WENO5
    #  define UV_VADV_WENO5
    #  define W_HADV_WENO5
    #  define W_VADV_WENO5
    #  define GLS_MIXING_3D
    #  define GLS_KOMEGA
    #  undef  MRL_WCI
    #  define OBC_SPECIFIED_WEST
    #  define FRC_BRY
    #  define ANA_BRY
    #  define Z_FRC_BRY
    #  define M2_FRC_BRY
    #  define M3_FRC_BRY
    #  define T_FRC_BRY
    #  define AVERAGES
    #  define AVERAGES_K
    # else
    #  define UV_VIS2
    #  define UV_VIS_SMAGO
    #  define LMD_MIXING
    #  define LMD_SKPP
    #  define LMD_BKPP
    #  define MRL_WCI
    # endif
    # ifdef MRL_WCI
    #  define WKB_WWAVE
    #  define WKB_OBC_WEST
    #  define WAVE_ROLLER
    #  define WAVE_FRICTION
    #  define WAVE_STREAMING
    #  define MRL_CEW
    #  define ANA_BRY_WKB
    # else
    #  define WAVE_MAKER_JONSWAP
    #  undef  WAVE_MAKER_GAUSSIAN
    # endif
    # define ANA_GRID
    # define ANA_INITIAL
    # define ANA_SMFLUX
    # define ANA_STFLUX
    # define ANA_SSFLUX
    # define ANA_SRFLUX
    # define ANA_SST
    # define ANA_BTFLUX
    # define OBC_WEST
    # define SPONGE
    # define WET_DRY
    # define NS_PERIODIC
    # undef SEDIMENT
    # ifdef SEDIMENT
    #  define SUSPLOAD
    #  define BEDLOAD
    #  undef  MORPHODYN
    # endif
    # undef  DIAGNOSTICS_UV
    # define PGF_BASIC_JACOBIAN
