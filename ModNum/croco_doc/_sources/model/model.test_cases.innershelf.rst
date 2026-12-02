.. _testcase_innershelf:

Inner Shelf
===========

Compare wind driven innershelf dynamics between 2D Ekman theory and CROCO 
numerical solution :cite:p:`estrade_cross-shelf_2008,marchesiello_upwelling_2010`.

All the necessary files to run the test case are provided in the `TEST_CASES/INNERSHELF`
directory (``cppdefs_INNERSHELF.h``, ``param_INNERSHELF.h``, ``croco_INNERSHELF.nml``).

Variations of the test case :

================= ===========================================================
INNERSHELF        Full case with advection, salinity and LMD mixing (default)
INNERSHELF_EKMAN  Simplified linear case for comparison with 2D Ekman theory
================= ===========================================================

INNERSHELF case
---------------

The ``cppdefs_INNERSHELF.h`` contains only the necessary options to compile the model
for the inner shelf test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # undef  NBQ
  # define SOLVE3D
  # define UV_COR
  # define UV_ADV
  # define SALINITY
  # define NONLIN_EOS
  # define LMD_MIXING
  # undef  GLS_MIXING
  # ifdef LMD_MIXING
  #  define LMD_SKPP
  #  define LMD_BKPP
  #  define LMD_RIMIX
  #  define LMD_CONVEC
  # endif
  # define ANA_GRID
  # define ANA_INITIAL
  # define AVERAGES
  # define ANA_SSFLUX
  # define ANA_SRFLUX
  # define ANA_STFLUX
  # define ANA_BSFLUX
  # define ANA_BTFLUX
  # define ANA_SMFLUX
  # define NS_PERIODIC
  # define OBC_WEST
  # define SPONGE
  # define NO_FRCFILE
  # define NO_SPONGE_GRID
  # define NO_RESET_RHO0
  # define NO_LIMIT_BSTRESS


To compile the code, copy ``cppdefs_INNERSHELF.h`` to ``cppdefs.h`` and
``param_INNERSHELF.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_INNERSHELF.nml`` namelist file is
provided in the `TEST_CASES/INNERSHELF` directory; to run the test case,
pass it directly to the executable:

::

    cp TEST_CASES/INNERSHELF/cppdefs_INNERSHELF.h cppdefs.h
    cp TEST_CASES/INNERSHELF/param_INNERSHELF.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/INNERSHELF/croco_INNERSHELF.nml


INNERSHELF_EKMAN case
---------------------

The ``cppdefs_INNERSHELF_EKMAN.h`` file drops advection, salinity and the LMD mixing
scheme so that the simulation reduces to a linear Ekman balance for comparison with
the analytical 2D Ekman solution.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # undef  NBQ
  # define SOLVE3D
  # define UV_COR
  # define ANA_GRID
  # define ANA_INITIAL
  # define AVERAGES
  # define ANA_SSFLUX
  # define ANA_SRFLUX
  # define ANA_STFLUX
  # define ANA_BSFLUX
  # define ANA_BTFLUX
  # define ANA_SMFLUX
  # define NS_PERIODIC
  # define OBC_WEST
  # define SPONGE
  # define NO_FRCFILE
  # define NO_SPONGE_GRID
  # define NO_RESET_RHO0
  # define NO_LIMIT_BSTRESS

To compile the code, copy ``cppdefs_INNERSHELF_EKMAN.h`` to ``cppdefs.h`` and
``param_INNERSHELF_EKMAN.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_INNERSHELF_EKMAN.nml`` namelist file is
provided in the `TEST_CASES/INNERSHELF` directory; to run the test case,
pass it directly to the executable:

::

    cp TEST_CASES/INNERSHELF/cppdefs_INNERSHELF_EKMAN.h cppdefs.h
    cp TEST_CASES/INNERSHELF/param_INNERSHELF_EKMAN.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/INNERSHELF/croco_INNERSHELF_EKMAN.nml


**Results :**

.. figure:: figures/test_cases/test_cases_innershelf.png
            :scale: 50 %

            INNERSHELF EKMAN results : comparison with analytical solution


.. raw:: latex

    \clearpage