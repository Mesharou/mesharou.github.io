.. _testcase_shelfront:

Shelf front
============

All the necessary files to run the test case are provided in the TEST_CASES/SHELFRONT directory 
(``cppdefs_SHELFRONT.h``, ``param_SHELFRONT.h``, ``croco_SHELFRONT.nml``).


CPP options: 

::

  # undef  OPENMP
  # undef  MPI
  # define UV_ADV
  # define UV_COR
  # define SOLVE3D
  # define SALINITY
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_SSFLUX
  # define ANA_SRFLUX
  # define ANA_BTFLUX
  # define ANA_BSFLUX
  # define EW_PERIODIC
  # define NO_FRCFILE


To compile the code, copy this ``cppdefs_SHELFRONT.h`` to ``cppdefs.h`` in your running 
directory and run the ``jobcomp`` command.
::

    cp TEST_CASES/SHELFRONT/cppdefs_SHELFRONT.h cppdefs.h
    cp TEST_CASES/SHELFRONT/param_SHELFRONT.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/SHELFRONT/croco_SHELFRONT.nml

**Results :**    

.. figure:: figures/test_cases/test_cases_shelfront.png
            :scale: 50 %

            SHELFRONT results : temerature profile

.. raw:: latex

    \clearpage