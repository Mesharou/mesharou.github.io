.. _testcasesreview:

********************
Review of test cases
********************

List of the available test cases :

- ``ACOUSTIC`` — :ref:`see : Acoustic wave <testcase_acoustic>`
- ``BASIN`` — :ref:`see : Basin <testcase_basin>`
- ``CANYON``, ``CANYON_STRAT`` — :ref:`see : Canyon <testcase_canyon>`
- ``EQUATOR`` — :ref:`see : Equator <testcase_equator>`
- ``GRAV_ADJ`` — :ref:`see : Gravitational Adjustment <testcase_grav_adj>`
- ``IGW`` — :ref:`see : Internal Tide (COMODO) <testcase_igw>`
- ``INNERSHELF``, ``INNERSHELF_EKMAN`` — :ref:`see : Inner Shelf <testcase_innershelf>`
- ``INTERNAL`` — :ref:`see : Internal Tide <testcase_internal>`
- ``ISOLITON`` — :ref:`see : Internal Soliton <testcase_isoliton>`
- ``ANA_JET`` — :ref:`see : Baroclinic Jet <testcase_jet>`
- ``KH_INST``, ``KH_INST3D``, ``KH_INSTY`` — :ref:`see : Kelvin-Helmoltz Instability <testcase_kh_inst>`
- ``KILPATRICK`` — :ref:`see : Kilpatrick <testcase_kilpatrick>`
- ``MOVING_BATHY`` — no dedicated page yet
- ``OVERFLOW`` — :ref:`see : Gravitational/Overflow <testcase_overflow>`
- ``SANDBAR``, ``SANDBAR_OFFSHORE``, ``SANDBAR_ONSHORE`` — :ref:`see : Sandbar <sandbar>`
- ``SEAMOUNT`` — :ref:`see : Seamount <testcase_seamount>`
- ``SHELFRONT`` — :ref:`see : Shelf front <testcase_shelfront>`
- ``SHOREFACE`` — :ref:`see : Planar Beach <shoreface>`
- ``SOLITON`` — :ref:`see : Equatorial Rossby Wave <testcase_soliton>`
- ``SWASH`` — :ref:`see : Swash <swash>`
- ``TANK``, ``TANKY`` — :ref:`see : Tank <testcase_tank>`
- ``THACKER``, ``THACKER_2DV`` — :ref:`see : Thacker <testcase_thacker>`
- ``TIDAL_FLAT`` — :ref:`see : Sediment test cases <sediment>`
- ``TS_HADV_TEST``, ``TS_HADV_TEST_DIAG``, ``TS_HADV_TEST_ROT``, 
  ``TS_HADV_TEST_PER`` — :ref:`see : Horizontal tracer advection <testcase_ts_hadv_test>`
- ``UPWELLING`` — :ref:`see : Upwelling <testcase_upwelling>`
- ``VORTEX`` — :ref:`see : Baroclinic Vortex <testcase_vortex>`
- ``RIP``, ``RIP_TOPO_2D``, ``BISCA``, ``GRANDPOPO`` — :ref:`see : Rip Current <rip_current>`
- ``FLASH_RIP`` — :ref:`see : Flash Rips <flashrip>`
- ``ANA_DUNE``, ``DUNE``, ``DUNE3D`` — :ref:`see : Sediment test cases <sediment>`
- ``ESTUARY``, ``ESTUARY_SQUARE`` — :ref:`see : Sediment test cases <sediment>`
- ``RIVER`` — :ref:`see : River Runoff <testcase_river>`
- ``SEAGRASS`` — :ref:`see : Seagrass <TESTCASE_SEAGRASS>`
- ``SED_TOY``, ``SED_TOY_CONSOLID``, ``SED_TOY_FLOC_0D``, 
  ``SED_TOY_FLOC_1D``, ``SED_TOY_RESUSP``, ``SED_TOY_ROUSE`` — :ref:`see : Sediment test cases <sediment>`
- ``SC_KATO_PHILLIPS``, ``SC_WILLIS_DEARDORFF``, ``SC_DIURNAL_CYCLE``, ``SC_FORCED_EKBBL``,
  ``SC_FORCED_DBLEEK``, ``SC_FORCED_NONROTBBL``, 
  ``SC_FORCED_OSCNONROTBBL`` — Single column test cases, no dedicated page yet

To compile a test case, from the CROCO root directory copy
``TEST_CASES/<case>/cppdefs_<case>.h`` to ``cppdefs.h`` and
``TEST_CASES/<case>/param_<case>.h`` to ``param.h`` in your running directory,
then run the ``jobcomp`` script.
The compiled ``croco`` executable is placed in that same running directory.
To run the test case, pass it the ``croco_<case>.nml`` namelist file already
provided in the ``TEST_CASES/<case>`` directory:

::

    cp TEST_CASES/<case>/cppdefs_<case>.h cppdefs.h
    cp TEST_CASES/<case>/param_<case>.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/<case>/croco_<case>.nml

.. tip::

    All test cases are provided with Python plot scripts (and for some Matlab scripts also) to
    obtain a figure illustrating each one.



.. toctree::
   :maxdepth: 2

   model.test_cases.basin
   model.test_cases.canyon
   model.test_cases.equator
   model.test_cases.innershelf
   model.test_cases.river
   model.test_cases.overflow
   model.test_cases.seamount
   model.test_cases.shelfront
   model.test_cases.soliton
   model.test_cases.thacker
   model.test_cases.upwelling
   model.test_cases.vortex
   model.test_cases.internal
   model.test_cases.igw
   model.test_cases.jet
   model.test_cases.shoreface
   model.test_cases.rip
   model.test_cases.flashrip
   model.test_cases.sandbar
   model.test_cases.swash
   model.test_cases.tank
   model.test_cases.acoustic
   model.test_cases.grav_adj
   model.test_cases.isoliton
   model.test_cases.kh_inst
   model.test_cases.ts_hadv_test.rst
   model.test_cases.sediment.rst
   model.test_cases.kilpatrick.rst
   model.test_cases.seagrass.rst
