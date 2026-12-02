.. _testcase_basin:

Basin
=====

This is a rectangular, flat-bottomed basin with double-gyre wind forcing. 
It produces a western boundary current flowing into a central Gulf Stream 
which goes unstable and generates eddies if resolution is increased.

All the necessary files to run the test case are provided in the ``TEST_CASES/BASIN`` 
directory (``cppdefs_BASIN.h``, ``param_BASIN.h``, ``croco_BASIN.nml``).

The ``cppdefs_BASIN.h`` contains only the necessary options to compile the model for the basin test case. 

CPP options:

::

    # undef  OPENMP
    # undef  MPI
    # define UV_ADV
    # define UV_COR
    # define UV_VIS2
    # define SOLVE3D
    # define TS_DIF2
    # define BODYFORCE
    # define ANA_GRID
    # define ANA_INITIAL
    # define ANA_SMFLUX
    # define ANA_STFLUX
    # define ANA_BTFLUX
    # define NO_FRCFILE
    # undef  STOGEN
    # define PGF_FLAT_BOTTOM

To compile the code, copy this ``cppdefs_BASIN.h`` to ``cppdefs.h`` 
in your running directory and run the ``jobcomp`` command. 

::

    cp TEST_CASES/BASIN/cppdefs_BASIN.h cppdefs.h
    cp TEST_CASES/BASIN/param_BASIN.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp


The ``croco.nml`` file is provided in the ``TEST_CASES/BASIN`` directory. 
To run the test case :

::
     
    ./croco TEST_CASES/BASIN/croco_BASIN.nml


**Results :**

.. figure:: figures/test_cases/test_cases_basin.png
            :scale: 50 %

            BASIN results : density (up) and sea surface elevation (down)

.. raw:: latex

    \clearpage