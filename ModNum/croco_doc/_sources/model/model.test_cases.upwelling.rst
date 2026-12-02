.. _testcase_upwelling:

Upwelling
=========

All the necessary files to run the test case are provided in the TEST_CASES/UPWELLING
directory (``cppdefs_UPWELLING.h``, ``param_UPWELLING.h``, ``croco_UPWELLING.nml``).

The ``cppdefs_UPWELLING.h`` contains only the necessary options to compile the model
for the UPWELLING test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # define SOLVE3D
  # define UV_COR
  # define UV_ADV
  # define ANA_GRID
  # define ANA_INITIAL
  # define AVERAGES
  # define SALINITY
  # define NONLIN_EOS
  # define ANA_SSFLUX
  # define ANA_SRFLUX
  # define ANA_STFLUX
  # define ANA_BSFLUX
  # define ANA_BTFLUX
  # define ANA_SMFLUX
  # define LMD_MIXING
  # define LMD_SKPP
  # define LMD_BKPP
  # define LMD_RIMIX
  # define LMD_CONVEC
  # define EW_PERIODIC
  # define NO_FRCFILE



To compile the code, copy ``cppdefs_UPWELLING.h`` to ``cppdefs.h`` and
``param_UPWELLING.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_UPWELLING.nml`` namelist file is
provided in the TEST_CASES/UPWELLING directory; to run the test case,
pass it directly to the executable:

::

    cp TEST_CASES/UPWELLING/cppdefs_UPWELLING.h cppdefs.h
    cp TEST_CASES/UPWELLING/param_UPWELLING.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/UPWELLING/croco_UPWELLING.nml

**Settings :**

**Results :**    

.. figure:: figures/test_cases/test_cases_upwelling.png
            :scale: 50 %

            UPWELLING results : temperature

.. raw:: latex

    \clearpage