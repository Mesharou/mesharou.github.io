.. _testcase_overflow:

Gravitational/Overflow
======================

All the necessary files to run the test case are provided in the TEST_CASES/OVERFLOW directory (``cppdefs_OVERFLOW.h``, ``param_OVERFLOW.h``, ``croco_OVERFLOW.nml``).

The ``cppdefs_OVERFLOW.h`` contains only the necessary options to compile the model
for the OVERFLOW test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # define UV_ADV
  # define UV_COR
  # define UV_VIS2
  # define TS_DIF2
  # define TS_MIX_GEO
  # define SOLVE3D
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_BTFLUX
  # define NO_FRCFILE




To compile the code, copy ``cppdefs_OVERFLOW.h`` to ``cppdefs.h`` and
``param_OVERFLOW.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_OVERFLOW.nml`` namelist file is
provided in the TEST_CASES/OVERFLOW directory; to run the test case,
pass it directly to the executable:

::

    cp TEST_CASES/OVERFLOW/cppdefs_OVERFLOW.h cppdefs.h
    cp TEST_CASES/OVERFLOW/param_OVERFLOW.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/OVERFLOW/croco_OVERFLOW.nml


**Results :**
 
.. figure:: figures/test_cases/test_cases_overflow.png
            :scale: 50 %

            OVERFLOW results : initial state (up) and density evolution (down)

.. raw:: latex

    \clearpage