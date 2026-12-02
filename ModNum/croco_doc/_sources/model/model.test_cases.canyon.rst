.. _testcase_canyon:

Canyon
======

All the necessary files to run the test case are provided in the ``TEST_CASES/CANYON``
directory (``cppdefs_CANYON.h``, ``param_CANYON.h``, ``croco_CANYON.nml``).

Variations of the test case :

================= =======================================================
CANYON            Idealized canyon over a uniform-density ocean (default)
CANYON_STRAT      Idealized canyon over a stratified ocean
================= =======================================================

The ``cppdefs_CANYON.h`` file contains the options required to compile CROCO for the canyon test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # define UV_ADV
  # define UV_COR
  # define SOLVE3D
  # define EW_PERIODIC
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_BTFLUX
  # define NO_FRCFILE


To compile, copy ``cppdefs_CANYON.h`` to ``cppdefs.h`` in your run 
directory, then run ``jobcomp``:

::

    cp TEST_CASES/CANYON/cppdefs_CANYON.h cppdefs.h
    cp TEST_CASES/CANYON/param_CANYON.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp



The ``croco.nml`` file is provided in the ``TEST_CASES/CANYON`` directory. 
To run the test case:

::
     
    ./croco TEST_CASES/CANYON/croco_CANYON.nml


**Results :**

.. figure:: figures/test_cases/test_cases_canyon.png
            :scale: 50 %

            CANYON results : density (up) and sea surface elevation (down)

.. raw:: latex

    \clearpage