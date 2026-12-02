.. _sediment:

Sediment test cases
===================

All the necessary files to run the test case are provided in the TEST_CASES directory 
(cppdefs_<CASE>.h, param_<CASE>.h, croco_<CASE>.nml):

-  in the DUNE directory for the DUNE, ANA_DUNE and DUNE3D cases;
-  in the SED_TOY directory for the SED_TOY_ROUSE, SED_TOY_CONSOLID, SED_TOY_RESUSP, 
   SED_TOY_FLOC_0D and SED_TOY_FLOC_1D cases;
-  in the TIDAL_FLAT directory for the TIDAL_FLAT case;
-  in the ESTUARY directory for the ESTUARY case   

DUNE cases
----------
   
Migration of a dune composed by different sand classes. Bedload process only. 

The cppdefs_<CASE>.h contains only the necessary options to compile the model for the
<CASE> test cases (with CASE: ANA_DUNE, DUNE and DUNE3D).

Variations of the test case :

================= =========================================================
DUNE              2D dune migration, two sand fractions (default)
DUNE3D            3D extension: sand bump migration under a barotropic flow
ANA_DUNE          2D dune migration with an analytical bedload formulation
================= =========================================================

CPP options:
::

  # undef  OPENMP
  # undef  MPI
  # define M2FILTER_NONE
  # define UV_ADV
  # define NEW_S_COORD
  # undef  UV_COR
  # define SOLVE3D
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SSFLUX
  # define ANA_SRFLUX
  # define ANA_STFLUX
  # define ANA_BSFLUX
  # define ANA_BTFLUX
  # define ANA_SMFLUX
  # define OBC_WEST
  # define OBC_EAST
  # define ANA_SSH
  # define ZCLIMATOLOGY
  # define ANA_M2CLIMA
  # define M2CLIMATOLOGY
  # define SEDIMENT
  # undef  MUSTANG
  # define MORPHODYN
  # define GLS_MIXING
  # define NO_FRCFILE
  # define OBC_COM_ZCHAPMAN
  # define OBC_COM_M2SPECIFIED_WEST
  # define OBC_COM_M2CHARACT_EAST


=> For Mustang model, just add: 
::

  # define  MUSTANG
  # ifdef MUSTANG
  #  define key_MUSTANG_V2
  # endif

=> For USGS sediment model, just add: 
::

  # define SEDIMENT
  # ifdef SEDIMENT
  #  undef  SUSPLOAD
  #  define BEDLOAD
  #  undef  BEDLOAD_WENO5
  #  define BEDLOAD_WULIN
  #  define TAU_CRIT_WULIN
  # endif



DUNE case (default)
*********************


Dune 2m. Sediment composed of two sand fractions. stratigraphy diagnostics

To compile the code, copy ``cppdefs_DUNE.h`` to ``cppdefs.h`` and ``param_DUNE.h`` to
``param.h`` in your running directory, then run the ``jobcomp`` script. The
``croco_DUNE.nml`` namelist file is provided in the TEST_CASES/DUNE directory;
to run the test case, pass it directly to the executable:

::

   cp TEST_CASES/DUNE/cppdefs_DUNE.h cppdefs.h
   cp TEST_CASES/DUNE/param_DUNE.h param.h
   cp OCEAN/jobcomp .
   ./jobcomp
   ./croco TEST_CASES/DUNE/croco_DUNE.nml



**Results :**

.. figure:: figures/test_cases/MUSTANG_CHANNEL.png
   :align: center

   Fine sand fraction after 10 days in the seabed. The red line indicates the initial position of the dune.


DUNE3D case
*********************

Extension of the DUNE case in 3D. Migration of a Sand bump forced by a barotropic constant flow. 
The test cas is available in the TEST_CASES/DUNE directory (``cppdefs_DUNE3D.h``, ``param_DUNE3D.h``, 
``croco_DUNE3D.nml``). 

To compile the code, copy ``cppdefs_DUNE3D.h`` to ``cppdefs.h`` and ``param_DUNE3D.h`` to
``param.h`` in your running directory, then run the ``jobcomp`` script. The
``croco_DUNE3D.nml`` namelist file is provided in the TEST_CASES/DUNE directory;
to run the test case, pass it directly to the executable:

::

   cp TEST_CASES/DUNE/cppdefs_DUNE3D.h cppdefs.h
   cp TEST_CASES/DUNE/param_DUNE3D.h param.h
   cp OCEAN/jobcomp .
   ./jobcomp
   ./croco TEST_CASES/DUNE/croco_DUNE3D.nml





**Results :**

.. figure:: figures/test_cases/MUSTANG_BOSSE_J0.png
   :align: center
   :scale: 80 %

   Sand bump at initialization

.. figure:: figures/test_cases/MUSTANG_BOSSE_J20.png
   :align: center
   :scale: 80 %

   Sand bump after 20 days


ANA_DUNE case
*********************

Adaptation of the DUNE case. Migration of a sand dune with an analytical bedload formulation that 
provides an analytical solution for the dune evolution :cite:p:`long_numerical_2008`.
The test case is available in the TEST_CASES/DUNE directory (``cppdefs_ANA_DUNE.h``, ``param_ANA_DUNE.h``, ``croco_ANA_DUNE.nml``). 


CPP options, available in the ``cppdefs_ANA_DUNE.h`` file:

=> For Mustang model ::

   # define MUSTANG
   # ifdef MUSTANG
   #  define key_MUSTANG_V2
   #  define key_ANA_bedload
   # endif

=> For USGS sediment model ::

   # define SEDIMENT
   # ifdef SEDIMENT
   #  undef  SUSPLOAD
   #  define BEDLOAD
   #  undef  BEDLOAD_WENO5
   #  define BEDLOAD_MARIEU
   #  undef  BEDLOAD_SLUMP
   #  undef  BEDLOAD_SHALLOW_LIMIT
   #  define NO_BSTRESS_UPWIND
   # endif

The file also unconditionally sets ``# undef SLOPE_LESSER`` after including ``cppdefs_dev.h``.

To compile the code, copy ``cppdefs_ANA_DUNE.h`` to ``cppdefs.h`` and
``param_ANA_DUNE.h`` to ``param.h`` in your running directory, then run the
``jobcomp`` script. The ``croco_ANA_DUNE.nml`` namelist file is provided in the
TEST_CASES/DUNE directory; to run the test case, pass it directly to the
executable:

::

   cp TEST_CASES/DUNE/cppdefs_ANA_DUNE.h cppdefs.h
   cp TEST_CASES/DUNE/param_ANA_DUNE.h param.h
   cp OCEAN/jobcomp .
   ./jobcomp
   ./croco TEST_CASES/DUNE/croco_ANA_DUNE.nml

**Results :**

.. figure:: figures/test_cases/MUSTANG_ANA.png
   :align: center
   :scale: 80 %

   Comparison between dune propagation (every 30 mins) simulated 
   with CROCO/MUSTANG and computed using the analytical solution 

.. raw:: latex

    \clearpage



SED_TOY cases
-------------

Single column test case.
The test cases are available in the TEST_CASES/SED_TOY directory.

Variations of the test case :

================= ================================================
SED_TOY_ROUSE     Sediment suspension vs. Rouse theory in a 1DV framework
SED_TOY_CONSOLID  1DV erosion, deposition and consolidation of mixed/cohesive sediment
SED_TOY_RESUSP    1DV stratigraphy evolution from resuspension/settling cycles
SED_TOY_FLOC_0D   0D flocculation, comparison with laboratory experiments
SED_TOY_FLOC_1D   1DV flocculation dynamics along a tidal cycle
================= ================================================

CPP options: ::


   # undef  OPENMP
   # undef  MPI
   # define NEW_S_COORD
   # define SOLVE3D
   # undef  NONLIN_EOS
   # define SALINITY
   # undef  UV_VIS2
   # define ANA_GRID
   # define ANA_INITIAL
   # define ANA_SMFLUX
   # define ANA_SRFLUX
   # define ANA_STFLUX
   # define ANA_SSFLUX
   # define ANA_BTFLUX
   # define ANA_BSFLUX
   # define EW_PERIODIC
   # define NS_PERIODIC
   # define SEDIMENT
   # undef  MUSTANG
   # undef  MORPHODYN
   # define NO_FRCFILE

SED_TOY/ROUSE case
******************

Testing sediment suspension in a 1DV framework to verify the agreement with Rouse theory 


CPP options: 
::     

   # define ANA_VMIX
   # define BODYFORCE

=> For Mustang model, just add: ::

   # define MUSTANG

=> For USGS sediment model, just add: ::

   # define SEDIMENT
   # define SUSPLOAD
   # undef  BEDLOAD
   # define SED_TAU_CD_CONST

To compile the code, copy ``cppdefs_SED_TOY_ROUSE.h`` to ``cppdefs.h`` and
``param_SED_TOY_ROUSE.h`` to ``param.h`` in your running directory, then run the
``jobcomp`` script. The ``croco_SED_TOY_ROUSE.nml`` namelist file is provided in
the TEST_CASES/SED_TOY directory; to run the test case, pass it directly
to the executable:

::

   cp TEST_CASES/SED_TOY/cppdefs_SED_TOY_ROUSE.h cppdefs.h
   cp TEST_CASES/SED_TOY/param_SED_TOY_ROUSE.h param.h
   cp OCEAN/jobcomp .
   ./jobcomp
   ./croco TEST_CASES/SED_TOY/croco_SED_TOY_ROUSE.nml


**Results :**


.. figure:: figures/test_cases/MUSTANG_1DV.png
   :align: center
   :scale: 80 %

   Comparison between suspended concentration and analytical Rouse profiles for 6 different settling velocities 


SED_TOY/CONSOLID case
**************************

This 1DV test case exemplifies the sequence of depth-limited erosion, deposition, and compaction that 
characterizes the response of mixed and cohesive sediment in the model. From COAWST experiments, 
Cohesive and mixed sediment in the Regional Ocean Modeling System (ROMS v3.6) implemented in the 
Coupled Ocean–Atmosphere–Wave–Sediment Transport Modeling System (COAWST r1234) :cite:p:`sherwood_cohesive_2018`


2 sand classes and 2 mud classes, cohesive behaviour, up to 38 days :

CPP options: ::

   # define SEDIMENT
   # define SUSPLOAD
   # undef  BEDLOAD
   # undef  BBL
   # define GLS_MIXING
   # define GLS_KOMEGA
   # define MIXED_BED
   # undef  COHESIVE_BED

To compile the code, copy ``cppdefs_SED_TOY_CONSOLID.h`` to ``cppdefs.h`` and
``param_SED_TOY_CONSOLID.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_SED_TOY_CONSOLID.nml`` namelist file is
provided in the TEST_CASES/SED_TOY directory; to run the test case, pass
it directly to the executable:

::

   cp TEST_CASES/SED_TOY/cppdefs_SED_TOY_CONSOLID.h cppdefs.h
   cp TEST_CASES/SED_TOY/param_SED_TOY_CONSOLID.h param.h
   cp OCEAN/jobcomp .
   ./jobcomp
   ./croco TEST_CASES/SED_TOY/croco_SED_TOY_CONSOLID.nml


**Results :**

.. figure:: figures/test_cases/consolid_usgs.jpg
   :align: center
   :scale: 60 %

   Evolution of equilibrium bulk critical stress profile for 
   erosion (red solid line) and the instantaneous profile of 
   bulk critical stress for erosion (blue solid line)


SED_TOY/RESUSP case
***************************************************************************

This 1DV test case to demonstrate the evolution of stratigraphy caused by 
resuspension and subsequent settling of different class of sediment during 
time-dependent bottom shear stress events. From COAWST experiments, Cohesive 
and mixed sediment in the Regional Ocean Modeling System (ROMS v3.6) 
implemented in the Coupled Ocean–Atmosphere–Wave–Sediment Transport Modeling 
System (COAWST r1234) :cite:p:`sherwood_cohesive_2018`


2 sand classes and 2 mud classes, non cohesive behaviour:

CPP options to add: ::

   # define SEDIMENT
   # define SUSPLOAD
   # undef  BEDLOAD
   # undef  BBL
   # define GLS_MIXING
   # define GLS_KOMEGA
   # define MIXED_BED
   # undef  COHESIVE_BED


To compile the code, copy ``cppdefs_SED_TOY_RESUSP.h`` to ``cppdefs.h`` and
``param_SED_TOY_RESUSP.h`` to ``param.h`` in your running directory, then run the
``jobcomp`` script. The ``croco_SED_TOY_RESUSP.nml`` namelist file is provided in
the TEST_CASES/SED_TOY directory; to run the test case, pass it directly
to the executable:

::

   cp TEST_CASES/SED_TOY/cppdefs_SED_TOY_RESUSP.h cppdefs.h
   cp TEST_CASES/SED_TOY/param_SED_TOY_RESUSP.h param.h
   cp OCEAN/jobcomp .
   ./jobcomp
   ./croco TEST_CASES/SED_TOY/croco_SED_TOY_RESUSP.nml

**Results :**

.. figure:: figures/test_cases/resusp_usgs.jpg
   :align: center
   :scale: 60 %

   Double surface stress event and response on stratigraphy 5 days later    


.. raw:: latex

    \clearpage



.. _TESTCASE_FLOCMOD:


SED_TOY_FLOC_0D – comparison with laboratory experiments
********************************************************

This test case simulates a laboratory experiment dedicated to flocculation experiments under 
controlled conditions (see :cite:t:`verney_behaviour_2011`). Natural SPM were mixed in a jar and 
agitation was tuned to simulate turbulence variations during a tidal cycle. G values ranged 
from 1 s-1 (around slack periods) to 12 s-1 (during flood/ebb periods). Floc size were monitored 
using a CCD camera, and PSD were extracted from image processing routines. 

.. figure:: figures/test_cases/flocmod/flocmod_Figure0D.png
   :align: center
   :scale: 80 %


This test case has a 1DV structure but current is set to 0 (no advection, no diffusion), and 
settling is not allowed (Ws = 0 m.s-1 for all classes). Shear rate is imposed using experimental 
values in each vertical grid cell. 

The initial concentration is set to 0.093 g.l-1 (experimental value) and the initial distribution 
is spread over the floc size classes lower than 50 :math:`\mu m`.

15 floc classes are used, logarithmically distributed from 4 :math:`\mu m` to 1500 :math:`\mu m`. 
Primary particle size is set to 4 :math:`\mu m` and nf = 1.9. CROCO time step is set to 2 s.

To compile the code, copy ``cppdefs_SED_TOY_FLOC_0D.h`` to ``cppdefs.h`` and
``param_SED_TOY_FLOC_0D.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_SED_TOY_FLOC_0D.nml`` namelist file is
provided in the TEST_CASES/SED_TOY directory; to run the test case, pass
it directly to the executable:

::

   cp TEST_CASES/SED_TOY/cppdefs_SED_TOY_FLOC_0D.h cppdefs.h
   cp TEST_CASES/SED_TOY/param_SED_TOY_FLOC_0D.h param.h
   cp OCEAN/jobcomp .
   ./jobcomp
   ./croco TEST_CASES/SED_TOY/croco_SED_TOY_FLOC_0D.nml


*Shear aggregation and binary shear fragmentation only*
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    

FLOCMOD main parameters are : alpha = 0.43 and beta = 0.1.

Initial floc size distribution is far from the equilibrium, and FLOCMOD fails to reproduce the first 
flocculation period. After the first flood period, FLOCMOD and experimental results are in good agreement 
considering the D50. The settling phase observed in the experiment from 06:00 to 07:00 is not simulated in 
the 0D model. 

.. figure:: figures/test_cases/flocmod/flocmod_0D_ref.png
   :align: center

*Shear aggregation, binary shear fragmentation and floc erosion*
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

FLOCMOD main parameters are : alpha = 0.35 , beta = 0.1 , f_ero_frac = 0.4 and f_ero_iv = 3.

FLOCMOD reference is the shear aggregation/fragmentation test detailed above.

.. figure:: figures/test_cases/flocmod/flocmod_0D_erosion.png
   :align: center


The median floc size dynamics is globally similar to the reference, however flocculation is more 
intense as part of shear fragmentation is attributed to floc erosion, hence flocs are less fragmented 
globally. We can also notice that erosion mode maintains a bimodal distribution, with a microfloc 
population (due to erosion) and macrofloc population varying in time with turbulence.

.. figure:: figures/test_cases/flocmod/flocmod_0D_comparison.png
   :align: center

.. raw:: latex

    \clearpage


SED_TOY_FLOC_1D - 1DV case
**************************

This test case illustrates the vertical flocculation dynamics along a tidal cycle. 15 floc classes are used, 
logarithmically distributed from 4 :math:`\mu m` to 1500 :math:`\mu m`. Primary particle size is set to 4 :math:`\mu m` 
and nf = 1.9. CROCO time step is set to 10s.

CROCO main parameters are : h = 5 m, 50 vertical layers. A sinusoidal forcing is applied. 

MUSTANG parameters : E0 = 0.0005 kg.m-3 and toce = 0.3N.m-2. 

FLOCMOD main parameters are : alpha = 0.4 and beta = 0.2, including shear erosion and binary 
fragmentation: f_ero_frac = 0.5 and f_ero_iv = 4. 

The shear rate varied from O(0.1 s-1) during slack to O(50 s-1) during max flood/ebb currents close to the bed. 
In the upper part of the water column, the shear rate is lower, and reaches up to O(1 s-1) during maximum current 
velocities. 

.. figure:: figures/test_cases/flocmod/flocmod_1DV.png
      :align: center


This tidal forcing induces resuspension during high shear stress periods, and SSC reaches up to 0.5 g/L close to the bed. 
Floc size distribution strongly varies along the tide, with the smallest floc sizes (:math:`~50 \mu m`) close to the bed 
during maximum flood/ebb periods and the largest (:math:`~500  \mu m`) during slack periods. We can note that 
flocculation starts earlier in the upper part of the water column, due to i) lower shear rate and ii) larger SSC values. 
Next flocs settle and accumulate close to the bed before settling in the sediment compartment.


.. figure:: figures/test_cases/flocmod/flocmod_1DV_2.png
      :align: center

.. figure:: figures/test_cases/flocmod/flocmod_1DV_3.png
            :align: center


To compile the code, copy ``cppdefs_SED_TOY_FLOC_1D.h`` to ``cppdefs.h`` and
``param_SED_TOY_FLOC_1D.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_SED_TOY_FLOC_1D.nml`` namelist file is
provided in the TEST_CASES/SED_TOY directory; to run the test case, pass
it directly to the executable:

::

   cp TEST_CASES/SED_TOY/cppdefs_SED_TOY_FLOC_1D.h cppdefs.h
   cp TEST_CASES/SED_TOY/param_SED_TOY_FLOC_1D.h param.h
   cp OCEAN/jobcomp .
   ./jobcomp
   ./croco TEST_CASES/SED_TOY/croco_SED_TOY_FLOC_1D.nml

*Adding differential settling aggregation*
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

For this test, the same setup as above is used, and aggregation by differential settling is also 
activated (L_ADS=.TRUE.). Adding a complementary aggregation term (and a constant fragmentation term) 
induces a more intense flocculation, especially in the upper half of the water column, where the shear stress 
is less intense (D50 greater than 1mm). Close to the bed, the floc dynamics is similar to the reference, 
except during slack period where settling is dominant.
As a consequence, large floc sizes imply lower SSC especially in the upper part of the water column.

.. figure:: figures/test_cases/flocmod/flocmod_ASH_ASH+ADS_comp.png
                :align: center

.. raw:: latex

    \clearpage

*Adding “low negative mass option” mneg_param = 0.001 g/L*.*
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

This test case is similar to the first 1DV test case (ADS not activated), except that low negative mass 
is “allowed” to limit the number of sub time steps. This means that when the total negative mass is below mneg_param, 
negative classes have their masses set to 0 and the remaining positive classes are proportionally lowered to ensure 
mass conservation.

Results are very similar both in term of SSC and floc D50, hence validating the possibility to use this option to 
improve computation time. For this 1DV configuration, activating this option decreased the computation time of about 30%.


.. figure:: figures/test_cases/flocmod/flocmod_mneg_mneg1_comp.png
         :align: center

.. raw:: latex

    \clearpage

*Passing from 15 classes to 8 classes*
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

This last test concerns the number of classes to be used. The 15 original sediment classes are : 
[4; 6; 9; 14; 21; 33; 50; 77; 118; 180; 275; 421; 643; 982; 1500] in :math:`\mu m`.
We run exactly the same configuration but with 8 classes : 
[50; 77; 118; 180; 275; 421; 643; 982] in :math:`\mu m`.

In this case, flocculation is less intense, which can be explained by a less important numerical 
diffusion induced by small size classes (aggregating with the largest). 

.. figure:: figures/test_cases/flocmod/flocmod_15classes_8classes_comp.png
            :align: center

.. raw:: latex

    \clearpage

Very similar results compared with our reference (15 classes) can be obtained when tuning alpha (= 0.8) and f_ero_frac ( = 0.3).


.. figure:: figures/test_cases/flocmod/flocmod_15classes_8classes_adjust_comp.png
            :align: center

Switching from 15 to 8 classes is crucial in term of computation time, saving up to 85% of computation time.

.. raw:: latex

    \clearpage



TIDAL_FLAT case
---------------

2DV tidal flat with a sediment mixture (mud, fine sand, medium sand) - suspension only 
            

CPP options: ::

    # undef  OPENMP
    # undef  MPI
    # undef  NONLIN_EOS
    # define NEW_S_COORD
    # define SALINITY
    # define UV_ADV
    # define TS_HADV_WENO5
    # define TS_VADV_WENO5
    # define UV_HADV_WENO5
    # define UV_VADV_WENO5
    # define UV_COR
    # define SOLVE3D
    # define UV_VIS2
    # define GLS_MIXING
    # define ANA_INITIAL
    # define WET_DRY
    # define TS_DIF2
    # define SPONGE
    # define ANA_GRID
    # define ANA_INITIAL
    # define ANA_SMFLUX
    # define ANA_SRFLUX
    # define ANA_STFLUX
    # define ANA_SSFLUX
    # define ANA_BTFLUX
    # define ANA_BSFLUX
    # define OBC_WEST
    # define FRC_BRY
    # ifdef FRC_BRY
    #  define ANA_BRY
    #  define Z_FRC_BRY
    #  define OBC_M2CHARACT
    #  define OBC_REDUCED_PHYSICS
    #  define M2_FRC_BRY
    #  undef  M3_FRC_BRY
    #  define T_FRC_BRY
    # endif

    # undef  SEDIMENT
    # define MUSTANG
    # ifdef SEDIMENT
    #  define SUSPLOAD
    #  undef  BEDLOAD
    # endif
    # ifdef MUSTANG
    #  undef  key_MUSTANG_V2
    # endif
    # define NO_FRCFILE


To compile the code, copy ``cppdefs_TIDAL_FLAT.h`` to ``cppdefs.h`` and
``param_TIDAL_FLAT.h`` to ``param.h`` in your running directory, then run the
``jobcomp`` script. The ``croco_TIDAL_FLAT.nml`` namelist file is provided in the
TEST_CASES/TIDAL_FLAT directory; to run the test case, pass it directly to
the executable:

::

   cp TEST_CASES/TIDAL_FLAT/cppdefs_TIDAL_FLAT.h cppdefs.h
   cp TEST_CASES/TIDAL_FLAT/param_TIDAL_FLAT.h param.h
   cp OCEAN/jobcomp .
   ./jobcomp
   ./croco TEST_CASES/TIDAL_FLAT/croco_TIDAL_FLAT.nml

.. figure:: figures/test_cases/MUSTANG_TFLAT2DV.png
   :align: center
   :scale: 80 %

   Bottom mud concentration evolution over several tidal cycles


.. raw:: latex

    \clearpage

.. _TESTCASE_ESTUARY:

ESTUARY case
------------

The ESTUARY configuration is a 3D test case corresponding to a schematic 
estuary forced by a schematic tide to the west and a river flow to the east. 

Sediments are defined with 2 classes: 1 sand and 1 mud.

The bottom is initialized with a mixture of 60% mud and 40% sand.

This testcase can be used in morphostatic or morphodynamic mode by activating 
the cppkey MORPHODYN (see 
:ref:`Morphodynamic with MUSTANG <mustang_morphodynamic>` for details).

You can also see the effect of a dredging area (see
:ref:`MUSTANG namelist <mustang_nml>`, dredging part) at the mouth of the
estuary. (see also :ref:`dredging details <mustang_dredging_details>` for
this feature)

Variations of the test case :

================= ================================================
ESTUARY           Schematic estuary, dx = 600 m (default)
ESTUARY_SQUARE    Same estuary at finer resolution, dx = 100 m
================= ================================================

ESTUARY_SQUARE has no dedicated file set in TEST_CASES/ESTUARY; it is
selected by setting ``testcase_name = 'ESTUARY_SQUARE'`` in a copy of
``croco_ESTUARY.nml`` (and adjusting ``param.h`` grid size accordingly).

.. figure:: figures/test_cases/test_cases_estuary_bathy.png
         :align: center

         Schematic bathymetry of the ESTUARY test case

.. figure:: figures/test_cases/test_cases_estuary_dredgingzone.png
         :align: center

         Location of dredging and dumping areas (in black) in the ESTUARY test case


To compile the code, copy ``cppdefs_ESTUARY.h`` to ``cppdefs.h`` and
``param_ESTUARY.h`` to ``param.h`` in your running directory, then run the
``jobcomp`` script. The ``croco_ESTUARY.nml`` namelist file is provided in the
TEST_CASES/ESTUARY directory; to run the test case, pass it directly to
the executable:

::

   cp TEST_CASES/ESTUARY/cppdefs_ESTUARY.h cppdefs.h
   cp TEST_CASES/ESTUARY/param_ESTUARY.h param.h
   cp OCEAN/jobcomp .
   ./jobcomp
   ./croco TEST_CASES/ESTUARY/croco_ESTUARY.nml


.. code-block:: fortran

  # undef  OPENMP
  # undef  MPI
  # undef  NONLIN_EOS
  # define NEW_S_COORD
  # define SALINITY
  # define UV_ADV
  # define TS_HADV_WENO5
  # define TS_VADV_WENO5
  # define UV_HADV_WENO5
  # define UV_VADV_WENO5
  # define UV_COR
  # define SOLVE3D
  # define UV_VIS2
  # define GLS_MIXING
  # define ANA_INITIAL
  # define WET_DRY
  # define TS_DIF2
  # define SPONGE
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_SRFLUX
  # define ANA_STFLUX
  # define ANA_SSFLUX
  # define ANA_BTFLUX
  # define ANA_BSFLUX
  # define OBC_WEST
  # define FRC_BRY
  # ifdef FRC_BRY
  #  define ANA_BRY
  #  define Z_FRC_BRY
  #  define OBC_M2CHARACT
  #  define OBC_REDUCED_PHYSICS
  #  define M2_FRC_BRY
  #  undef  M3_FRC_BRY
  #  define T_FRC_BRY
  # endif
  # undef  SEDIMENT
  # define MUSTANG
  # ifdef SEDIMENT
  #  define SUSPLOAD
  #  undef  BEDLOAD
  # endif
  # ifdef MUSTANG
  #  undef  key_MUSTANG_V2
  # endif
  # define PSOURCE
  # define ANA_PSOURCE
  # define MASKING
  # define NO_FRCFILE


After one month in a MORPHODYN case, you can see the evolution at the mouth of 
the estuary and the dredging/dumping effect.

.. figure:: figures/test_cases/test_cases_estuary_morpho_1month.png
         :align: center

         Evolution of estuary mouth after one month