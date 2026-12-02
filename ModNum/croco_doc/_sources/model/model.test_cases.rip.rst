.. _rip_current:

Rip Current
===========

Rip currents are strong, seaward flows formed by longshore variation of the wave-induced 
momentum flux. They are responsible for the recirculation of water accumulated on a beach 
by a weaker and broader shoreward flow. Here, we consider longshore variation of the 
wave-induced momentum flux due to breaking at barred bottom topography with an imposed 
longshore perturbation, as in :cite:t:`weir_vortex_2011` but in the 3D case. The basin is 
rectangular (768 m by 768 m) and the topography is constant over time and based on field 
surveys at Duck, North Carolina. Shore-normal, monochoromatic waves (1m, 10s) are imposed 
at the offshore boundary and propagate through the WKB wave model coupled with the 3D 
circulation model :cite:p:`uchiyama_wavecurrent_2010`. The domain is periodic in the 
alongshore direction. We assume that the nearshore boundary is reflectionless, and there 
is no net outflow at the offshore boundary. 

All the necessary files to run the test case are provided in the TEST_CASES/RIP directory 
(RIP, BISCA, RIP_TOPO_2D, GRANDPOPO).

The ``cppdefs_RIP.h`` contains only the necessary options to compile the model
for the RIP test case.

**Related CPP options:**

================= ====================================================================
RIP               Idealized Duck Beach with 3D topography (default)
BISCA             Semi-realistic Biscarosse Beach (needs input files)
RIP_TOPO_2D       Idealized Duck with longshore uniform topography
GRANDPOPO         Idealized longshore uniform terraced beach (Grand Popo, Benin)
ANA_TIDES         Adds idealized tidal variations
WAVE_MAKER & NBQ  Wave resolving rather than wave-averaged case (#undef MRL_WCI)
================= ====================================================================


**CPP options:**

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


To compile the code, copy ``cppdefs_RIP.h`` to ``cppdefs.h`` and
``param_RIP.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_RIP.nml`` namelist file is
provided in the TEST_CASES/RIP directory; to run the test case,
pass it directly to the executable:

::

    cp TEST_CASES/RIP/cppdefs_RIP.h cppdefs.h
    cp TEST_CASES/RIP/param_RIP.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/RIP/croco_RIP.nml


**Results :**
 
.. figure:: figures/test_cases/test_cases_rip.png
            :scale: 50 %

            RIP results : velocity


.. raw:: latex

    \clearpage