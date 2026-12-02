Contents & Architecture
========================

Architecture
~~~~~~~~~~~~

A classical work architecture consists in:

::

  croco/croco
  croco/croco_tools
  croco/croco_pytools
  CONFIGS

To run a CROCO simulation, you need to follow these 3 steps:

* complete the pre-processing (for realistic cases)
  => see Pre-processing tutorials using Matlab (croco_tools) or Python (croco_pytools)

* set-up the parameters and setting files (``param.h`` and ``cppdefs.h``) 
  and compiled the model

* set-up the input file ``croco.nml`` and run the model

CROCO contents, main inputs and setting files are described in the following:


Contents of CROCO source code
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

CROCO and its tools are distributed in separate repositories ``croco``, 
``croco_tools`` for Matlab version and ``croco_pytools`` for Python version.

The ``croco`` repository contains the model itself with the following directories and files:

======================== ===============================================================================================================
**AGRIF**                Agrif library for nesting
**BENCH**                Testing scripts
**LICENSES**             Licenses of the third-party modules bundled with CROCO
**MPI_NOLAND**           Fortran utility to determine the optimal MPI decomposition to supress land computation
**MUSTANG**              MUSTANG sediment model and SUBSTANCE module source files
**OBSTRUCTION**          OBSTRUCTION module source files
**OCEAN**                CROCO source files
**PISCES**               PISCES biogeochemical model source files
**SCRIPTS**              Scripts for plurimonth runs, online analysis tools, and coupled simulations
**STOGEN**               Stochastic parameterization source files (stochastic process generation)
**TEST_CASES**           Test cases namelists and useful files (cppdefs.h, param.h, croco.nml, visualization scripts for each test case)
**XIOS**                 XIOS I/O server library
``CHANGELOG.md``         List of changes per CROCO version
``cppdefs_full.md``      Full reference list of CROCO CPP keys, with description
``croco_full.nml``       Full reference list of ``croco.nml`` parameters, with default values
``LICENSE.txt``          Main CROCO license
``README.md``            Informations on CROCO version
``requirements.txt``     Python dependencies required to run the **BENCH** scripts
``create_config.bash``   | Script to setup your configuration. It creates a configuration directory,
                         | and copy useful files in it from **croco**, **croco_tools** and
                         | **croco_pytools** sources
======================== ===============================================================================================================
