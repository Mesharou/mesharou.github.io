.. _testcase_seamount:

Seamount
==========
All the necessary files to run the test case are provided in the TEST_CASES/SEAMOUNT
directory (``cppdefs_SEAMOUNT.h``, ``param_SEAMOUNT.h``, ``croco_SEAMOUNT.nml``).

The ``cppdefs_SEAMOUNT.h`` contains only the necessary options to compile the model
for the SEAMOUNT test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # define UV_ADV
  # define UV_COR
  # define SOLVE3D
  # define SALINITY
  # define NONLIN_EOS
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_SSFLUX
  # define ANA_SRFLUX
  # define ANA_BTFLUX
  # define ANA_BSFLUX
  # define NO_FRCFILE



To compile the code, copy ``cppdefs_SEAMOUNT.h`` to ``cppdefs.h`` and
``param_SEAMOUNT.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_SEAMOUNT.nml`` namelist file is
provided in the TEST_CASES/SEAMOUNT directory; to run the test case,
pass it directly to the executable:

::

    cp TEST_CASES/SEAMOUNT/cppdefs_SEAMOUNT.h cppdefs.h
    cp TEST_CASES/SEAMOUNT/param_SEAMOUNT.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/SEAMOUNT/croco_SEAMOUNT.nml


**Results :**    

.. figure:: figures/test_cases/test_cases_seamount.png
            :scale: 50 %

            SEAMOUNT results : bottom speed

.. raw:: latex

    \clearpage