.. _testcase_thacker:

Thacker
=======

This test case was introduced by :cite:t:`thacker_exact_1981` for the nonlinear shallow-water equations. 

All the necessary files to run the test case are provided in the TEST_CASES/THACKER
directory (``cppdefs_THACKER.h``, ``param_THACKER.h``, ``croco_THACKER.nml``).

Variations of the test case :

================= ================================================
THACKER           Rotating, axisymmetric parabolic basin (default)
THACKER_2DV       Non-rotating, 2D (x-z) parabolic basin
================= ================================================

The ``cppdefs_THACKER.h`` contains only the necessary options to compile the model
for the THACKER test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI

  # define SOLVE3D
  # define UV_COR
  # define UV_ADV
  # undef  UV_VIS2
  # define WET_DRY
  # define NEW_S_COORD
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_BTFLUX
  # define ANA_SMFLUX
  # define ANA_SRFLUX
  # define ANA_STFLUX
  # define NO_FRCFILE
  # define PGF_FLAT_BOTTOM


To compile the code, copy ``cppdefs_THACKER.h`` to ``cppdefs.h`` and
``param_THACKER.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_THACKER.nml`` namelist file is
provided in the TEST_CASES/THACKER directory; to run the test case,
pass it directly to the executable:

::

    cp TEST_CASES/THACKER/cppdefs_THACKER.h cppdefs.h
    cp TEST_CASES/THACKER/param_THACKER.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/THACKER/croco_THACKER.nml


**Results :**    

.. figure:: figures/test_cases/test_cases_thacker_zcomp.png
            :scale: 50 %

            THACKER results : elevation


.. raw:: latex

    \clearpage