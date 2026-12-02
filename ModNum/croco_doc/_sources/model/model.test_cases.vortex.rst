.. _testcase_vortex:

Baroclinic Vortex
==================

Free evolution of a baroclinic vortex (South West drift) that retains part of 
its initial axisymmetric shape as advective effects compensate for weak-amplitude 
Rossby-wave dispersion in its wake. 1-way and 2-way nesting were tested with this 
configuration :cite:p:`mcwilliams_evolution_1979,penven_evaluation_2006,debreu_two-way_2012`.

All the necessary files to run the test case are provided in the 
``TEST_CASES/VORTEX`` directory (``cppdefs_VORTEX.h``, ``param_VORTEX.h``, ``croco_VORTEX.nml``).

.. note:: 
  
  You can use the make_vortex.m matlab script to create netcdf forcing and initial 
  conditions. The resulting files are in ``TEST_CASES/VORTEX``.

The ``cppdefs_VORTEX.h`` contains only the necessary options to compile the model
for the VORTEX test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # undef  AGRIF
  # undef  AGRIF_2WAY
  # undef  NBQ
  # define SOLVE3D
  # define UV_COR
  # define UV_ADV
  # define ANA_STFLUX
  # define ANA_SMFLUX
  # define ANA_BSFLUX
  # define ANA_BTFLUX
  # define ANA_VMIX
  # define OBC_EAST
  # define OBC_WEST
  # define OBC_NORTH
  # define OBC_SOUTH
  # define SPONGE
  # define ZCLIMATOLOGY
  # define M2CLIMATOLOGY
  # define M3CLIMATOLOGY
  # define TCLIMATOLOGY
  # define ZNUDGING
  # define M2NUDGING
  # define M3NUDGING
  # define TNUDGING
  # define NO_FRCFILE
  # define PGF_FLAT_BOTTOM

To compile the code, copy ``cppdefs_VORTEX.h`` to ``cppdefs.h`` and
``param_VORTEX.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_VORTEX.nml`` namelist file is
provided in the TEST_CASES/VORTEX directory; to run the test case,
pass it directly to the executable:

::

    cp TEST_CASES/VORTEX/cppdefs_VORTEX.h cppdefs.h
    cp TEST_CASES/VORTEX/param_VORTEX.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/VORTEX/croco_VORTEX.nml

The ``croco_VORTEX.nml`` file indicates the location of forcing and initial
conditions files. The user can change the location of these files in the
namelist. The forcing and initial conditions files are provided in the
TEST_CASES/VORTEX directory.

::
    
  &croco_initial
    nrrec = 0
    ininame = "TEST_CASES/VORTEX/vortex_ini.nc"
  /

  &croco_grid
    grdname = "TEST_CASES/VORTEX/vortex_grd.nc"
  /

  &croco_climatology
    clmname = "TEST_CASES/VORTEX/vortex_clm.nc"
  /


**Results :**    

.. figure:: figures/test_cases/test_cases_vortex.png

            VORTEX results : 
            parent (grey lines) and child (black line) surface elevation (left) 
            difference between parent and child grid (cm) (right)

.. raw:: latex

    \clearpage