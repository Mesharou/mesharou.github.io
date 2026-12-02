.. _sandbar:

Sandbar 
=======


This test case is part of an effort to develop a comprehensive 3D nearshore model that 
predicts onshore and offshore sandbar migrations under storm and post-storm conditions, 
without the need to modify the model setting parameters. In this test, we attempt to 
reproduce the results of sandbar migration experiments, the European Large Installation 
Plan (LIP) experiments, which were carried out at full scale in Delft Hydraulics’s Delta 
Flume (Roelvink and Reniers, 1995). Hydrostatic wave-averaged simulations of LIP-1B 
(erosion) and LIP-1C (accretion) using CROCO are described in Shafiei et al. (2022), 
while wave-resolving simulations are in :cite:t:`marchesiello_tridimensional_2021` for 
hydrodynamics and :cite:t:`marchesiello_3d_2022` for morphodynamics.

In LIP, three types of experiments were carried out under different types of irregular 
waves, which subsequently resulted in a stable (1A), erosive (1B), and accretive (1C) 
beach state. The initial profile is linear in LIP-1A, with a slope of 1:30 and consisting 
of a median grain size of 0.22 mm. The final profile of LIP-1A was used as the initial 
profile of LIP-1B and the final profile of LIP-1B as the initial profile of LIP-1C. The 
wave conditions were a JONSWAP narrow-banded random wave spectrum with a peak enhancement 
factor of 3.3 and characteristic wave height and period: Hs =1.4m,Tp =5s (LIP-1B) and 
Hs =0.6m,Tp =8s (LIP-1C).Under this wave forcing, the sandbar developed during LIP-1B, 
increasing in height and migrating in the offshore direction. Under the accretive 
conditions of LIP-1C, the bar migration reversed to the onshore direction. For validation 
of currents and sand concentration, we consider the time 8 hours after initialization in 
experiment 1B and 7 hours in 1C. The LIP-1B and LIP-1C experiments lasted 18 and 13 hours, 
respectively. In both cases, the model was run for one hour with a morphological acceleration 
factor equal to 18 and 13 respectively. 

The model can be run using wave-averaged equations in hydrostatic mode or wave-resolving 
nonhydrostatic equations.

Wave-averaged solution (default)
--------------------------------

Here, wave-averaged equations are used that require parametrization of wave effects on 
morphodynamics. Bedload nonlinear wave-related transport is parametrized with the SANTOSS 
formulation, which follows the wave half-cycle concept to account for wave asymmetry and 
skewness. LIP1b and LIP1c experiments are conducted sequentially, meaning that the final 
bathymetry of LIP1b is the initial bathymetry of LIP1c. The numerical domain is 200 meters 
long and 4.1 m deep. The numerical domain is discretized using a uniform grid with horizontal 
resolution of 1.5 m and the number of vertical layers is 20 throughout the domain (the 
heights of the cells in the deep region and around the bar are about 21 cm and 5 cm 
respectively). 

For wave forcing, CROCO is fully coupled to built-in ray-theory spectrum-peak wave propagation 
model. The offshore wave height is forced at the model boundary with values of the experiments. 
The resulting Dean number :math:`\Omega=H_s/T_p W_s` clearly differentiates the erosive and 
accretive conditions. Apart from the forcing conditions, all other wave model parameters are 
the same for both cases. 

For the sediment transport model, the main calibration parameters to be tuned in the suspended 
load model are: the settling velocity :math:`W_s=25` mm/s; the critical bed shear stress 
:math:`\tau_{CE}=0.18 \, \text{N/m}^2`; and erosion rate 
:math:`E_0=0.001 \, \text{kg/m}^2\text{/s}`. For bed roughness, the bottom boundary layer 
model (BBL) uses empirical formulations for sand mobilization based on grain size and wave 
statistics. For bedload transport, SANTOSS is implemented with only one calibration parameter: 
the bedload factor, which is set to 0.5.


Wave-resolved solution (#define NBQ)
------------------------------------

In this case, we do not rely on parametrization for the bottom boundary layer or bedload 
transport, as as skewed-asymmetric waves are resolved explicitly, but we make sure that 
the wave-boundary layer is resolved, and that the first vertical level is in a sheet flow 
layer (about 10 times the grain size). This is particularly important for the onshore bar 
migration phase. Note that in our formulation, the turbulence intensity (calculated with 
the closure model) affects the sediment resuspension. A numerical wave maker forces the 
JONSWAP spectrum of linear waves at the offshore boundary (as in the laboratory experiments).

Bibliography: :cite:t:`roelvink1995`, :cite:t:`marchesiello_3d_2022`, :cite:t:`shafiei2023`

All the necessary files to run the test case are provided in the TEST_CASES/SANDBAR
directory (``cppdefs_SANDBAR.h``, ``param_SANDBAR.h``, ``croco_SANDBAR.nml``).

Variations of the test case :

================= ========================================================
SANDBAR_OFFSHORE  Erosive LIP-1B forcing, offshore bar migration (default)
SANDBAR_ONSHORE   Accretive LIP-1C forcing, onshore bar migration
================= ========================================================

The ``cppdefs_SANDBAR.h`` contains only the necessary options to compile the model for the SANDBAR test case.

CPP options:

::

  /*
   * SANDBAR test cases — Roelvink & Reniers (1995) LIP flume experiments.
   *
   * Two axes toggled via cppkeys in sandbar.jsonc:
   *   NBQ     : undef (default, hydrostatic MRL-WCI) → define for Boussinesq
   *             also switch param_file to param_Sandbar_nbq.h (LLm0=720, N=20)
   *   SEDIMENT: define (default, with morphodynamics) → undef for wave-only run
   *
   * Bar migration type (OFFSHORE is the LIP-1B default):
   */
  /* LIP-1B SANDBAR_OFFSHORE  */
  /* LIP-1C SANDBAR_ONSHORE  */

  # undef  OPENMP
  # undef  MPI
  /* define NBQ to use Boussinesq solver + param_Sandbar_nbq.h */
  # undef  NBQ
  # define SOLVE3D
  # define UV_ADV
  # define NEW_S_COORD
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
  /* ! NBQ */
  # ifndef NBQ
  #  define MRL_WCI
  #  ifdef MRL_WCI
  #   define WKB_WWAVE
  #   define MRL_CEW
  #   define WKB_OBC_WEST
  #   define WAVE_ROLLER
  #   define WAVE_FRICTION
  #   define WAVE_BREAK_TG86
  #   define WAVE_STREAMING
  #   undef  WAVE_RAMP
  #   define ANA_BRY_WKB
  #  endif
  #  define GLS_MIXING
  #  define GLS_KOMEGA
  #  undef  LMD_MIXING
  #  ifdef LMD_MIXING
  #   define LMD_SKPP
  #   define LMD_BKPP
  #  endif
  #  define BBL
  #  define BBL_BREAKING_STIR
  /* NBQ */
  # else
  #  define MPI
  #  define NBQ_PRECISE
  #  define WAVE_MAKER
  #  define UV_ADV
  #  define UV_HADV_WENO5
  #  define UV_VADV_WENO5
  #  define W_HADV_WENO5
  #  define W_VADV_WENO5
  #  define GLS_MIXING_3D
  #  define GLS_KOMEGA
  #  define ANA_BRY
  #  define Z_FRC_BRY
  #  define M2_FRC_BRY
  #  define M3_FRC_BRY
  #  define T_FRC_BRY
  #  define AVERAGES
  #  define AVERAGES_K
  #  define DIAGNOSTICS_EDDY
  /* NBQ */
  # endif
  # define SEDIMENT
  # ifdef SEDIMENT
  #  define SUSPLOAD
  #  ifndef NBQ
  #   define BEDLOAD
  #  endif
  #  define MORPHODYN
  #  define TCLIMATOLOGY
  #  define TNUDGING
  #  define ANA_TCLIMA
  # endif
  # undef  STATIONS
  # ifdef STATIONS
  #  define ALL_SIGMA
  # endif
  # undef  DIAGNOSTICS_TS
  # ifdef DIAGNOSTICS_TS
  #  define DIAGNOSTICS_TS_ADV
  # endif
  # define NO_FRCFILE
  # undef  BBL_WAVE_SKEWNESS
  # define BBL_BREAKING_STIR
  # define GLS_COASTAL_ROUGHNESS
  # define COASTAL_BSTRESS_TKE

  # ifndef MRL_WCI
  #  define WAVE_MAKER_JONSWAP
  # endif

To compile the code, copy ``cppdefs_SANDBAR.h`` to ``cppdefs.h`` and
``param_SANDBAR.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_SANDBAR.nml`` namelist file is
provided in the TEST_CASES/SANDBAR directory; to run the test case,
pass it directly to the executable:

::

    cp TEST_CASES/SANDBAR/cppdefs_SANDBAR.h cppdefs.h
    cp TEST_CASES/SANDBAR/param_SANDBAR.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/SANDBAR/croco_SANDBAR.nml
    

**Results :**
 
.. figure:: figures/test_cases/test_cases_sandbar_valid.png
            :scale: 70 %

            SANDBAR results : validation of offshore sandbar migration against LIP-1B flume experiment


.. raw:: latex

    \clearpage