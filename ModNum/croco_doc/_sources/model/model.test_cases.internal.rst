.. _testcase_internal:

Internal Tide
=============

Internal Gravity Wave solution over a ridge :cite:p:`di_lorenzo_numerical_2006`.

All the necessary files to run the test case are provided in the TEST_CASES/INTERNAL directory (``cppdefs_INTERNAL.h``, ``param_INTERNAL.h``, ``croco_INTERNAL.nml``).

The ``cppdefs_INTERNAL.h`` contains only the necessary options to compile the model
for the INTERNAL test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # define SOLVE3D
  # define UV_COR
  # define UV_ADV
  # define BODYTIDE
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_BTFLUX
  # define ANA_SMFLUX
  # define ANA_SRFLUX
  # define ANA_STFLUX
  # define ANA_VMIX
  # define EW_PERIODIC
  # define NS_PERIODIC
  # ifdef INTERNALSHELF
  #  undef   EW_PERIODIC
  #  define OBC_EAST
  #  define OBC_WEST
  #  define SPONGE
  #  define ANA_SSH
  #  define ANA_M2CLIMA
  #  define ANA_M3CLIMA
  #  define ANA_TCLIMA
  #  define ZCLIMATOLOGY
  #  define M2CLIMATOLOGY
  #  define M3CLIMATOLOGY
  #  define TCLIMATOLOGY
  #  define M2NUDGING
  #  define M3NUDGING
  #  define TNUDGING
  # endif
  # define NO_FRCFILE




To compile the code, copy ``cppdefs_INTERNAL.h`` to ``cppdefs.h`` and
``param_INTERNAL.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_INTERNAL.nml`` namelist file is
provided in the TEST_CASES/INTERNAL directory; to run the test case,
pass it directly to the executable:

::

    cp TEST_CASES/INTERNAL/cppdefs_INTERNAL.h cppdefs.h
    cp TEST_CASES/INTERNAL/param_INTERNAL.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/INTERNAL/croco_INTERNAL.nml

**Results :**
 
.. figure:: figures/test_cases/test_cases_internal_rho.png
      :scale: 50 %

      INTERNAL results : generation of an internal wave

.. raw:: latex

    \clearpage