.. _testcase_acoustic:

Acoustic wave
=============

All the necessary files to run the test case are provided in the TEST_CASES/ACOUSTIC directory 
(``cppdefs_ACOUSTIC.h``, ``param_ACOUSTIC.h``, ``croco_ACOUSTIC.nml``).

The ``cppdefs_ACOUSTIC.h`` contains only the necessary options to compile the model for the
ACOUSTIC test case.

CPP options:

::

  # define ACOUSTIC_FORCING
  # undef  MPI
  # define NBQ
  # ifdef NBQ
  #  undef  NBQ_PRECISE
  # endif
  # undef  UV_VIS2
  # define SOLVE3D
  # define NEW_S_COORD
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_SRFLUX
  # define ANA_BTFLUX
  # define NO_FRCFILE
  # define PGF_FLAT_BOTTOM

To compile the code, copy ``cppdefs_ACOUSTIC.h`` to ``cppdefs.h`` and
``param_ACOUSTIC.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_ACOUSTIC.nml`` namelist file is
provided in the ``TEST_CASES/ACOUSTIC`` directory; to run the test case,
pass it directly to the executable:

::

    cp TEST_CASES/ACOUSTIC/cppdefs_ACOUSTIC.h cppdefs.h
    cp TEST_CASES/ACOUSTIC/param_ACOUSTIC.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/ACOUSTIC/croco_ACOUSTIC.nml

.. raw:: latex

    \clearpage
