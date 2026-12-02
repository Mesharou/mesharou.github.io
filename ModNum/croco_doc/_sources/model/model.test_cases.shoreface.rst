.. _shoreface:

Planar Beach
============

This test case is a littoral flow driven by obliquely incident waves on a plane beach
with a uniform slope of 1:80. The model is forced by monochromatic waves computed 
with the WKB wave model :cite:p:`uchiyama_wavecurrent_2010` propagating offshore 
waves with 2 m significant wave height, a peak period of 10 s at an angle of 10° 
off the shore-normal direction. The horizontal extent of the domain is 1180 m in x 
(cross- shore), 140 m in y (alongshore) with grid spacings of dx = dy = 20 m. The 
model coordinates have a west-coast orientation, with the offshore open boundary 
located at x = 0. The resting depth h varies linearly from 12 m offshore, and is 
discretized with 20 uniform vertical sigma levels. Boundary conditions are alongshore 
periodicity, weeting-drying conditions at shore and open boundary conditions at the 
offshore boundary. Rotation is excluded with f = 0. There is no lateral momentum 
diffusion, stratification, nor surface wind/heat/freshwater fluxes. Breaking 
acceleration is given by the :cite:t:`church_effects_1993` formulation in the WKB 
model and wave-enhanced vertical mixing is computed by the first-order turbulent closure 
model, K-Profile Parameterization (KPP).

All the necessary files to run the test case are provided in the TEST_CASES/SHOREFACE 
directory (``cppdefs_SHOREFACE.h``, ``param_SHOREFACE.h``, ``croco_SHOREFACE.nml``).



CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # define SOLVE3D
  # define UV_ADV
  # undef  MASKING
  # define WET_DRY
  # define NEW_S_COORD
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_SSFLUX
  # define ANA_SRFLUX
  # define ANA_SST
  # define ANA_BTFLUX
  # define NS_PERIODIC
  # define OBC_WEST
  # define SPONGE
  # define MRL_WCI
  # ifdef MRL_WCI
  #  undef  WAVE_OFFLINE
  #  ifndef WAVE_OFFLINE
  #   define WKB_WWAVE
  #   define WKB_OBC_WEST
  #   define WAVE_FRICTION
  #   undef  WAVE_ROLLER
  #   undef  MRL_CEW
  #   define ANA_BRY_WKB
  #  endif
  # endif
  # define LMD_MIXING
  # define LMD_SKPP
  # define LMD_BKPP
  # undef  BBL
  # undef  SEDIMENT
  # ifdef SEDIMENT
  #  define SUSPLOAD
  #  define BEDLOAD
  #  define TCLIMATOLOGY
  #  define TNUDGING
  #  define ANA_TCLIMA
  # endif


  # define GLS_COASTAL_ROUGHNESS
  # define WKB_SHORELIKE_BRY

To compile the code, copy ``cppdefs_SHOREFACE.h`` to ``cppdefs.h`` and
``param_SHOREFACE.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_SHOREFACE.nml`` namelist file is
provided in the TEST_CASES/SHOREFACE directory; to run the test case,
pass it directly to the executable:

::

    cp TEST_CASES/SHOREFACE/cppdefs_SHOREFACE.h cppdefs.h
    cp TEST_CASES/SHOREFACE/param_SHOREFACE.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/SHOREFACE/croco_SHOREFACE.nml


**Results :**    

.. figure:: figures/test_cases/test_cases_shoreface.png
            :scale: 50 %

            SHOREFACE results : Eulerian velocities (left), Stokes velocities (center), Vertical mixing (right)

.. raw:: latex

    \clearpage