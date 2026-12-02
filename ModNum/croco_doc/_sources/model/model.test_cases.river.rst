.. _testcase_river:

River Runoff
============

All the necessary files to run the test case are provided in the `TEST_CASES/RIVER` directory (``cppdefs_RIVER.h``, ``param_RIVER.h``, ``croco_RIVER.nml``).
The test case explains how to set up two rivers:

- the south river is a river with a direction perpendicular to the coast and a constant discharge of 200 m3/s, a constant salinity of 0 psu and a constant temperature of 5 °C;
- the north river is a river with a direction parallel to the coast and a constant discharge of 200 m3/s, a constant salinity of 0 psu and a constant temperature of 5 °C.

The ``cppdefs_RIVER.h`` contains only the necessary options to compile the model
for the river test case.

CPP options:

::

  /* River run-off test problem */
  # undef  OPENMP
  # undef  MPI
  # define SOLVE3D
  # define UV_ADV
  # define UV_COR
  # define NONLIN_EOS
  # define SALINITY
  # define ANA_GRID
  # define MASKING
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_SSFLUX
  # define ANA_SRFLUX
  # define ANA_BTFLUX
  # define ANA_BSFLUX
  # define LMD_MIXING
  # define LMD_SKPP
  # define LMD_BKPP
  # define LMD_RIMIX
  # define LMD_CONVEC
  # define PSOURCE
  # undef  PSOURCE_MASS
  # define ANA_PSOURCE
  # define NS_PERIODIC
  # define NO_FRCFILE




To compile the code, copy ``cppdefs_RIVER.h`` to ``cppdefs.h`` and
``param_RIVER.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_RIVER.nml`` namelist file is
provided in the `TEST_CASES/RIVER` directory; to run the test case,
pass it directly to the executable:

::

    cp TEST_CASES/RIVER/cppdefs_RIVER.h cppdefs.h
    cp TEST_CASES/RIVER/param_RIVER.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/RIVER/croco_RIVER.nml
    

The ``croco.nml`` file contains the following parameters to set up the two rivers:

::

  &croco_psource
    psource_Nsrc = 2
  /

  &croco_psource_data
    psource_Isrc(   1) =     3, psource_Jsrc(   1) =    54, psource_Dsrc(   1) =     1, psource_Qbar(   1) =  200.
    psource_Isrc(   2) =     3, psource_Jsrc(   2) =    40, psource_Dsrc(   2) =     0, psource_Qbar(   2) =  200.
  /

  &croco_psource_tracer
    psource_Lsrc(1,1) = T
    psource_Lsrc(1,2) = T
    psource_Lsrc(2,1) = T
    psource_Lsrc(2,2) = T
    psource_Tsrc0(1,1) = 5.
    psource_Tsrc0(1,2) = 0.
    psource_Tsrc0(2,1) = 5.
    psource_Tsrc0(2,2) = 0.
  /

**Settings :**

**Results :**
 
.. figure:: figures/test_cases/test_cases_river_salt.png
            :scale: 40 %

            RIVER results : river plume

.. raw:: latex

    \clearpage