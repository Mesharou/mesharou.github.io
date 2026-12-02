.. _testcase_kh_inst:

Kelvin-Helmoltz Instability
=====================================

This test case runs a Kelvin-Helmholtz instability between two fluid layers. It is part 
of experiments conducted with CROCO by :cite:t:`penney_diapycnal_2020`. The numerical 
simulations are performed using the non-hydrostatic, non-Boussinesq version of CROCO. 
While numerical simulations of KH instabilities are often considered in a periodic domain 
with rigid lid conditionsfor the upper boundary, the implementation presented here uses a 
free-surface upper boundary, with periodic lateral boundary conditions in the x- and 
y-directions. The setup is two-dimensional (default) or three-dimensional, with initial 
density distribution defined as two constant-density layers separated by a strongly 
stratified pycnocline, with a weak stable background stratification superimposed. The 
configuration parameters are chosen so that the necessary criterion for stratified shear 
instability, Ri < 1/4, is satisfied. U(z), the initial background flow providing the shear, 
is defined by a hyperbolic tangent profile, with the upper layer moving leftward, and the 
lower layer rightward. Small amplitude perturbations are required to kickstart the instability.

The existence of a free surface and compressibility adds two dynamical processes (surface and 
acoustic waves) compared to more traditional studies in incompressible, unbounded or rigid lid 
flows. With the chosen configurations where the instability develops far from the vertical 
boundaries, the impact of these additional processes is negligible, but in certain circumstances, 
surface and acoustic waves may play a role in modifying the turbulent cascade.

The results are sensitive to the resolution (1 m by default) and the choice of advection schemes 
and diffusion operator (implicit in the advection schemes or explicit).

All the necessary files to run the test case are provided in the TEST_CASES/KH_INST
directory (``cppdefs_KH_INST.h``, ``param_KH_INST.h``, ``croco_KH_INST.nml``).

Variations of the test case :

================= ================================================
KH_INST           2D X-slice configuration (default)
KH_INSTY          2D Y-slice configuration
KH_INST3D         3D configuration
================= ================================================

The ``cppdefs_KH_INST.h`` contains only the necessary options to compile the model
for the KH_INST test case.

CPP options:

::

  /* Default (X-slice):      LLm0=128, MMm0=1, N=128   */
  /* CPP KH_INSTY : Y-slice: LLm0=1,   MMm0=256, N=256 */
  /* CPP KH_INST3D : 3-D:    LLm0=256, MMm0=32,  N=256 */
  # define KH_INST
  # undef  KH_INSTY
  # undef  KH_INST3D

  # undef  MPI
  # define NBQ
  # undef  NBQ_PRECISE
  # undef  XIOS
  # define SOLVE3D
  # define NEW_S_COORD
  # define UV_ADV
  # define TS_HADV_WENO5
  # define TS_VADV_WENO5
  # define UV_HADV_WENO5
  # define UV_VADV_WENO5
  # define W_HADV_WENO5
  # define W_VADV_WENO5
  # undef  SALINITY
  # undef  PASSIVE_TRACER
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # undef  ANA_SRFLUX
  # define ANA_BTFLUX
  # define ANA_SSFLUX
  # define ANA_BSFLUX
  # ifndef KH_INSTY
  #  define EW_PERIODIC
  # else
  #  define NS_PERIODIC
  # endif
  # define NO_FRCFILE
  # define PGF_FLAT_BOTTOM


To compile the code, copy ``cppdefs_KH_INST.h`` to ``cppdefs.h`` and
``param_KH_INST.h`` to ``param.h`` in your running directory, then run
the ``jobcomp`` script. The ``croco_KH_INST.nml`` namelist file is
provided in the TEST_CASES/KH_INST directory; to run the test case,
pass it directly to the executable:

::

    cp TEST_CASES/KH_INST/cppdefs_KH_INST.h cppdefs.h
    cp TEST_CASES/KH_INST/param_KH_INST.h param.h
    cp OCEAN/jobcomp .
    ./jobcomp
    ./croco TEST_CASES/KH_INST/croco_KH_INST.nml


**Results :**
 
.. figure:: figures/test_cases/test_cases_khinst.png
            :scale: 50 %

            KH_INST results : instability generation


.. raw:: latex

    \clearpage