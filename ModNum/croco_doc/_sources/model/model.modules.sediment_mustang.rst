.. _CROCO_MUSTANG:

MUSTANG Sediment model
======================


MUSTANG presentation
--------------------

.. figure:: figures/mustang/Logo_Mustang_LR.jpg
           


MUSTANG (**MU**\d and **S**\and **T**\ran **ANS**\sport modelli **NG**) is a sediment 
module. Comparing to a pure hydrodynamical simulation, it adds variables relatives to sediment behavior 
such as sediment concentration in water and sediment bed evolution. 
This module has been developped by **Le Hir et al**, coupled with the hydrodynamic model **SiAM**. 
Then, it has continued to evolve, coupled with the parallelized **MARS3D** hydrodynamic model.
It is now renamed **MUSTANG** (MUd and Sand TranSport modelliNG) and is available in the **CROCO** 
community model since release 1.2.


The module provides for the modeling of two types of sediment transport:

* **Bedload**: sediment particles are set in motion from a certain critical tension. 
  They move by staying close to the bottom
* **Suspension**: sediment particles are suspended in the water column. 
  They are transported in the water column as a passive tracer with a settling velocity 
  through the advection-diffusion equation and eventually settle to the bottom.

MUSTANG module deals with various sediments classified into 3 types: GRAVEL, SAND and MUD. 
Gravels are transported only in bedload (no suspension). Sands can be transported by both types. 
Muds are transported only in suspension (no bedload).

From a sedimentary bottom consisting of a set of sedimentary facies, each of which is defined 
by a proportion of each of the classes, hydrosedimentary modeling consists of changing the 
proportions of each class of the sedimentary bottom as well as the thickness of the layers 
which constitute it, and therefore the bathymetry. It is then possible to inject the new 
bathymetry thus obtained into the hydrodynamic module (morphodynamic coupling).

MUSTANG computes these evolutions by taking into account several processes such as settling, flocculation, 
erosion fluxes, deposit fluxes, consolidation (porosity) in sediment bed, bedload transport for 
non-cohesive sediment, morphodynamic...


.. figure:: figures/mustang/main_processes.png
    :width: 12cm
    :align: center


There are 2 main options for this module:

* One equivalent to the previous module “mixsed” :cite:p:`le_hir_dynamics_2011` - **default**
* One developped by :cite:t:`mengual_numerical_2021`, which includes bedload
  processes :cite:p:`rivier_2017` -  **activated by cppkey #key_MUSTANG_V2**


MUSTANG sediment compartment is 1DV in the sediment part, all exchanges between horizontal meshes,
such as bedload, lateral erosion or sliding effect, are
done at the interface between sediment and water.


.. figure:: figures/mustang/mesh.png
    :width: 10cm
    :align: center

MUSTANG consider 3 types of sediment but all features are not available for all type of sediment:

+------------+--------------------------+----------------+----------------------------+
| Type       | | Bedload transport      | Suspended load | | Flocculation             |
|            | | (if #key_MUSTANG_V2    |                | | (if l_flocmod)           |
|            | | and l_bedload_n )      |                | |                          |
+------------+--------------------------+----------------+----------------------------+
| **MUD**    | NO                       | YES            | YES                        |
+------------+--------------------------+----------------+----------------------------+
| **SAND**   | YES                      | YES            | NO                         |
+------------+--------------------------+----------------+----------------------------+
| **GRAVEL** | YES                      | NO             | NO                         |
+------------+--------------------------+----------------+----------------------------+


Other substances can be defined via the susbstance module and can interact with sediment 
depending on their characteristics.

This documentation presents:

* in MUSTANG :ref:`user guide <userguide>`, input and output files format 
  are detailed and available cppkeys are listed with a description of the effect 
  of each key and a list of compatibility/incompatibility between keys
* in MUSTANG :ref:`technical documentation <technicaldocumentation>`, a description 
  of the insertion of MUSTANG calls in the CROCO temporal loop and a description of 
  the modelisation of the main processes

.. _userguide:

MUSTANG user guide
------------------

MUSTANG module can not be used alone, it needed an hydrodynamic model and the substance 
module.

In this documentation, the hydrodynamic model is **CROCO**. Hydrodynamic parametrization 
will not be detailed here, please refer to hydrodynamic module documentation.

To use MUSTANG in CROCO you will need to:

* define appropriate cppkeys in **cppdefs.h**. To activate MUSTANG within CROCO 
  environment, the **MUSTANG** and **SUBSTANCE** cppkeys must be defined. To 
  activate certains processes other cppkeys must be defined 
  (see :ref:`available cppkeys <available_cppkeys>`)
* define MUSTANG and SUBSTANCE files in CROCO input file **croco.nml**, these file 
  contains MUSTANG parameters and SUBSTANCE characteristics 
  (see :ref:`MUSTANG namelist <mustang_nml>`
  and :ref:`SUBSTANCE namelist <substance_nml>`)
* define appropriate dimensions in **param.h** file
* depending on the options you choose via your cppkeys and input file (MUSTANG 
  namelist and SUBSTANCE namelist), you will have to define other input file 
  such as :ref:`initialization file <mustang_init_file>`, 
  :ref:`wave file <mustang_wave_file>`, 
  :ref:`source with solid discharge file <mustang_river_file>`

Then you can compile and run CROCO as any other CROCO run.

.. note ::  
    
    MUSTANG is controlled through both CPP keys and input files. 
    For some processes it is needed to activate the options through a CPP key, 
    and also through a flag (true or false) in the input files


Input file: croco.nml
**********************

The name and location of the MUSTANG and SUBSTANCE input files are defined in 
CROCO input file **croco.nml** as follow: 

::

    &croco_sediments_mustang
      sedname_must = "paraMUSTANG.txt"
    /

    &croco_substance
      subsfilename = "parasubstance.txt"
    /




In this example, the files are located in the run directory (where croco 
executable is) but they could be placed in any directory. 
Therefore, example and test cases namelists 
could be found in MUSTANG/MUSTANG_NAMELIST source directory.

In particular, in MUSTANG_NAMELIST directory
(relative path from the current directory where croco executable is), 
a file **paraMUSTANG_default.txt** contains all default 
values used, if the user does not specify a parameter in the namelist file, 
the default value in MUSTANG_NAMELIST/paraMUSTANG_default.txt is used.

There is no default file for susbstance but a full example is given in 
MUSTANG_NAMELIST directory in MUSTANG source directory. 


Input file: param.h
*******************

Before the code compilation, the following dimensions must be defined in the 
**param.h** file to use SUBSTANCE and MUSTANG:

* ksdmin and ksdmax: integers corresponding to the layers of sediment (sediment 
  variables are allocated with ksdim:ksdmax dimension)
* ntrc_subs: number of substance corresponding to a tracer (advected)
* ntfix: number of fixed substance (not advected)
* ntrc_substot: total number of substance (= ntrc_subs + ntfix)

If these dimensions are modified, the code must be compiled again.

.. _substance_nml:

Input file: Substance namelist
******************************

Substance module allow to define 8 different types of substance with different behavior.
Sediments are defined as MUD, SAND or GRAVEL.

Substance input file contains at least 5 namelists and at most 10 namelists
depending on the cppkeys MUSTANG, key_benthic: 

* :ref:`nmlnbvar <nmlnbvar>`: number of each type of substance to be defined 
  (other than T (temperature) & S (salinity))
* :ref:`nmlpartnc <nmlpartnc>`: characterization of Non Constitutive Particulate subtances 
* :ref:`nmlpartsorb <nmlpartsorb>`: characterization of particulate susbtances 
  sorbed on an other particule
* :ref:`nmlvardiss <nmlvardiss>`: characterization of dissolved susbtances
* :ref:`nmlvarfix <nmlvarfix>`:characterization of fixed susbtances (not advected)
* :ref:`nmlgravels <nmlgravels>` (if MUSTANG only): characterization of GRAVEL substances 
* :ref:`nmlsands <nmlsands>` (if MUSTANG only): characterization of SAND substances
* :ref:`nnmlmuds <nmlmuds>` (if MUSTANG only): characterization of MUD substances
* :ref:`nmlvarbent <nmlvarbent>` (if key_benthic only): characterization of 
  benthic substances
* :ref:`nmlsubmassbalance <nmlsubmassbalance>`: 
  parameters for submassbalance computation (see also: 
  :ref:`Details on submassbalance computation <mustang_submassbalance_details>`)

Each namelist is described bellow with the description of each parameter.

.. _nmlnbvar:

&nmlnbvar namelist: 

* **nv_dis**: number of dissolved susbtances 
* **nv_ncp**: number of Non Constitutive Particulate subtances, like for 
  example trace metals, bacteria, nitrogen, organic matter. 
* **nv_fix**: number of fixed susbtances (not advected)
* **nv_bent**: number of benthic susbtances
* **nv_grav**: number of Constitutive susbtances type GRAVELS 
  (only if cppkey MUSTANG)
* **nv_sand**: number of Constitutive susbtances type SAND 
  (only if cppkey MUSTANG)
* **nv_mud**: number of Constitutive susbtances type MUD 
  (only if cppkey MUSTANG)
* **nv_sorb**: number of particulate susbtances sorbed on an other particule

.. note :: 

    If MUSTANG cpp key is not defined, **nv_grav**, **nv_sand** and **nv_mud** 
    are not read and **must not be present** 

.. _nmlgravels:

&nmlgravels namelist: each parameter is a vector of length nv_grav

* **name_var_n()**: name of variable
* **long_name_var_n()**: long name of variable
* **standard_name_var_n()**: standard name of variable
* **unit_var_n()**: string, unit of concentration of variable
* **flx_atm_n()**: uniform atmospherical deposition (unit/m2/s) 
* **cv_rain_n()**: concentration in rainwater (kg/m3 of water)
* **cini_wat_n()**: initial concentration in water column (kg/m3)
* **cini_air_n()**: initial concentration in air
* **l_out_subs_n()**: saving in output file if TRUE
* **init_cv_name_n()**: name of substance read from initial condition file
* **obc_cv_name_n()**: name of substance read from obc file
* **cini_sed_n()**: initial fraction in the seafloor (only if cppkey MUSTANG)
* **tocd_n()**: critical stress of deposition (N/m2) (only if cppkey MUSTANG)
* **ros_n()**: density of particle (kg/m3) (only if cppkey MUSTANG)
* **l_bedload_n()**: allow bedload transport if true (only if cppkey MUSTANG
  and key_MUSTANG_V2)
* **diam_n()**: diameter of particles (m)


.. note :: 

    If nv_grav = 0 this namelist is not read.
    
.. _nmlsands:

&nmlsands namelist: each parameter is a vector of length nv_sand

* **name_var_n()**: name of variable
* **long_name_var_n()**: long name of variable
* **standard_name_var_n()**: standard name of variable
* **unit_var_n()**: string, unit of concentration of variable
* **flx_atm_n()**: uniform atmospherical deposition (unit/m2/s) 
* **cv_rain_n()**: concentration in rainwater (kg/m3 of water)
* **cini_wat_n()**: initial concentration in water column (kg/m3)
* **cini_air_n()**: initial concentration in air
* **l_out_subs_n()**: saving in output file if TRUE
* **init_cv_name_n()**: name of substance read from initial condition file
* **obc_cv_name_n()**: name of substance read from obc file
* **cini_sed_n()**: initial fraction in the seafloor (only if cppkey MUSTANG)
* **tocd_n()**: critical stress of deposition (N/m2) (only if cppkey MUSTANG)
* **ros_n()**: density of particle (kg/m3) (only if cppkey MUSTANG)
* **l_bedload_n()**: allow bedload transport if true (only if cppkey MUSTANG
  and key_MUSTANG_V2)
* **diam_n()**: diameter of particles (m)
* **l_sand2D()**: treat sand variable as 2D variable if true 
  see :ref:`Treatment of high settling velocities: SAND variables <mustang_highsettlingvelocities>`)
* **l_outsandrouse()**: if true, use a reconstitution of a ROUSE profil 
  for output in water column (used only if l_sand2D is TRUE for this variable, 
  see :ref:`Treatment of high settling velocities: SAND variables <mustang_highsettlingvelocities>`)

.. note :: 

    If nv_sand = 0 this namelist is not read.

.. warning :: 

    If you have several sands in your simulation: 
    start with the coarser sands and continue more and more finely


.. _nmlmuds:

&nmlmuds namelist: each parameter is a vector of length nv_mud

* **name_var_n()**: name of variable
* **long_name_var_n()**: long name of variable
* **standard_name_var_n()**: standard name of variable
* **unit_var_n()**: string, unit of concentration of variable
* **flx_atm_n()**: uniform atmospherical deposition (unit/m2/s) 
* **cv_rain_n()**: concentration in rainwater (kg/m3 of water)
* **cini_wat_n()**: initial concentration in water column (kg/m3)
* **cini_air_n()**: initial concentration in air
* **l_out_subs_n()**: saving in output file if TRUE
* **init_cv_name_n()**: name of substance read from initial condition file
* **obc_cv_name_n()**: name of substance read from obc file
* **cini_sed_n()**: initial fraction in the seafloor (only if cppkey MUSTANG)
* **tocd_n()**: critical stress of deposition (N/m2) (only if cppkey MUSTANG)
* **ros_n()**: density of particle (kg/m3) (only if cppkey MUSTANG)
* **cobc_wat_n()**: boundaries uniform and constant concentration (kg/m3)
* **ws_free_opt_n()**: integer, choice of free settling formulation: 
  0 constant, 1 Van Leussen, 2 Winterwerp, 3 Wolanski (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_free_min_n()**: minimum setling velocity (m/s)  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_free_max_n()**: maximum setling velocity (m/s)  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_free_para_n(1:4,num substance)**: 4 additional parameters  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_hind_opt_n()**: choice of hindered settling formulation: 
  0 no hindered settling, 1 Scott, 2 Winterwerp, 3 Wolanski  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_hind_para_n(1:2,num substance)**: 2 additional parameters  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **diam_n()**: diameter of particles (m) (used only if 
  #key_mustang_flocmod is activated see 
  :ref:`FLOCMOD <mustang_flocculation>` )



.. note :: 

    If nv_mud = 0 this namelist is not read.
    


.. _nmlpartnc:

&nmlpartnc namelist: each parameter is a vector of length nv_ncp

* **name_var_n()**: name of variable
* **long_name_var_n()**: long name of variable
* **standard_name_var_n()**: standard name of variable
* **unit_var_n()**: string, unit of concentration of variable
* **flx_atm_n()**: uniform atmospherical deposition (unit/m2/s) 
* **cv_rain_n()**: concentration in rainwater (kg/m3 of water)
* **cini_wat_n()**: initial concentration in water column (kg/m3)
* **cini_air_n()**: initial concentration in air
* **l_out_subs_n()**: saving in output file if TRUE
* **init_cv_name_n()**: name of substance read from initial condition file
* **obc_cv_name_n()**: name of substance read from obc file
* **cini_sed_n()**: initial concentration in sediment (quantity/kg of 
  dry sediment)  (only if cppkey MUSTANG)
* **tocd_n()**: critical stress of deposition (N/m2) (only if cppkey MUSTANG)
* **ros_n()**: density of particle (kg/m3) (only if cppkey MUSTANG)
* **cobc_wat_n()**: boundaries uniform and constant concentration (kg/m3)
* **ws_free_opt_n()**: integer, choice of free settling formulation: 
  0 constant, 1 Van Leussen, 2 Winterwerp, 3 Wolanski (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_free_min_n()**: minimum setling velocity (m/s)  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_free_max_n()**: maximum setling velocity (m/s)  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_free_para_n(1:4,num substance)**: 4 additional parameters  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_hind_opt_n()**: choice of hindered settling formulation: 
  0 no hindered settling, 1 Scott, 2 Winterwerp, 3 Wolanski  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_hind_para_n(1:2,num substance)**: 2 additional parameters  (see :ref:`Settling velocity <mustang_settlingvelocity>`)


.. note :: 

    If nv_ncp = 0 this namelist is not read.

    If MUSTANG cpp key is not defined, **cini_sed_n**, **tocd_n**, **ros_n**, **ws_free_opt_n**, 
    **ws_free_para_n**, **ws_hind_opt_n**, **ws_hind_para_n** 
    are not read and must not be present 



.. _nmlpartsorb:

&nmlpartsorb namelist: each parameter is a vector of length nv_sorb

* **name_var_n()**: name of variable
* **long_name_var_n()**: long name of variable
* **standard_name_var_n()**: standard name of variable
* **unit_var_n()**: string, unit of concentration of variable
* **flx_atm_n()**: uniform atmospherical deposition (unit/m2/s) 
* **cv_rain_n()**: concentration in rainwater (kg/m3 of water)
* **cini_wat_n()**: initial concentration in water column (kg/m3)
* **cini_air_n()**: initial concentration in air
* **l_out_subs_n()**: saving in output file if TRUE
* **init_cv_name_n()**: name of substance read from initial condition file
* **obc_cv_name_n()**: name of substance read from obc file
* **cini_sed_n()**: initial concentration in sediment (quantity/kg of 
  dry sediment)  (only if cppkey MUSTANG)
* **cobc_wat_n()**: boundaries uniform and constant concentration (kg/m3)
* **name_varpc_assoc_n()**: name of associated particulate substance  
  on which this substance is sorbed


.. note :: 

    If nv_sorb = 0 this namelist is not read.

    If MUSTANG cpp key is not defined, **cini_sed_n** is not read and must not be present 


.. _nmlvardiss:

&nmlvardiss namelist: each parameter is a vector of length nv_dis

* **name_var_n()**: name of variable
* **long_name_var_n()**: long name of variable
* **standard_name_var_n()**: standard name of variable
* **unit_var_n()**: string, unit of concentration of variable
* **flx_atm_n()**: uniform atmospherical deposition (unit/m2/s) 
* **cv_rain_n()**: concentration in rainwater (kg/m3 of water)
* **cini_wat_n()**: initial concentration in water column (kg/m3)
* **cini_air_n()**: initial concentration in air
* **l_out_subs_n()**: saving in output file if TRUE
* **init_cv_name_n()**: name of substance read from initial condition file
* **obc_cv_name_n()**: name of substance read from obc file
* **cini_sed_n()**: initial concentration in sediment (quantity/kg of 
  dry sediment)  (only if cppkey MUSTANG)
* **cobc_wat_n()**: boundaries uniform and constant concentration (kg/m3)    

.. note :: 

    If nv_dis = 0 this namelist is not read.

    If MUSTANG cpp key is not defined, **cini_sed_n** is not read and must not be present 

.. _nmlvarfix:

&nmlvarfix namelist: each parameter is a vector of length nv_fix

* **name_var_fix()**: name of variable
* **long_name_var_fix()**: long name of variable
* **standard_name_var_fix()**: standard name of variable
* **unit_var_fix()**: string, unit of concentration of variable
* **cini_wat_fix()**: initial concentration in water column (kg/m3)
* **l_out_subs_fix()**: saving in output file if TRUE
* **init_cv_name_fix()**: name of substance read from initial condition file

.. note :: 

    If nv_fix = 0 this namelist is not read.

.. _nmlvarbent:

&nmlvarbent namelist: each parameter is a vector of length nv_bent

* **name_var_bent()**: name of variable
* **long_name_var_bent()**: long name of variable
* **standard_name_var_bent()**: standard name of variable
* **unit_var_bent()**: string, unit of concentration of variable
* **cini_bent()**: initial concentration 
* **l_out_subs_bent()**: saving in output file if TRUE

.. note :: 

    If nv_bent = 0 or cppkey key_benthic is not defined, this namelist is not read.


.. _nmlsubmassbalance:

&nmlsubmassbalance namelist: (see also: 
  :ref:`Details on submassbalance computation <mustang_submassbalance_details>`)

* **submassbalance_l**: activate submassblance computation if TRUE (default = FALSE)
* **submassbalance_nb_border**: number of polygons and lines (default = 0)
* **submassbalance_input_file**: path of the input file 
  (see format information here: 
  :ref:`submassbalance input file format <mustang_submassbalance_inputfile>`)
  (if '' or 'all_domain', only one budget zone is taking into account 
  (all the domain) and any fluxes threw open borders), (default = "")
* **submassbalance_output_file**: path of the output file 
  (in netcdf, more information here: 
  :ref:`submassbalance output file format <mustang_submassbalance_outputfile>`),
  (default = "outsubmassbalance.nc")
* **submassbalance_dtout**:  = output frequency in hours (h) (default = 1.)
* **submassbalance_date_start**: = starting date for budget/fluxes 
  computing, exemple '1999/01/01 00:00:00' , (default = "1999/01/01 00:00:00")

.. _mustang_nml:

Input file: Mustang namelist
****************************

.. note :: 

    If the user does not specify a parameter in the namelist file, 
    the default value in MUSTANG_NAMELIST/paraMUSTANG_default.txt is used

    This default input files incorporates all the parameters that are needed 
    for both V1 or V2 MUSTANG versions. Therefore, not all parameters are used, 
    depending on the set of CPP keys or booleans included in the MUSTANG input file itself.

    All the parameters in the paraMUSTANG_default.txt are read first, before reading 
    the user-defined input file defined in croco.nml. The parameters defined in the user-defined 
    namelist file will overwrite those defined in the default file. 
    The user-defined input file can either be a full copy of the default input file, 
    or only define the parameters that matter the most for a specific configuration. 
    In the later case, even if the parameters are not mentionned, 
    the namelist group section needs to be present in the file even if empty, e.g.: 
    
    :: 
    
      &namsedim_deposition
      /
      


Mustang input file contains at least 14 namelists and at most 16 namelists
depending on the cppkeys key_MUSTANG_V2, key_noTSdiss_insed:

* :ref:`namsedim_init <namsedim_init>`: relative to sediment initialization
* :ref:`namsedim_layer <namsedim_layer>`: relative to sediment layers 
  characterization and active layer
* :ref:`namsedim_bottomstress <namsedim_bottomstress>`: relative to bottom shear stress
* :ref:`namsedim_deposition <namsedim_deposition>`: relative to sediment deposition
* :ref:`namsedim_erosion <namsedim_erosion>`: relative to sediment erosion
* :ref:`namsedim_poro <namsedim_poro>`: relative to porosity
* :ref:`namsedim_bedload <namsedim_bedload>`: relative to sediment bedload 
  (only if key_MUSTANG_V2)
* :ref:`namsedim_lateral_erosion <namsedim_lateral_erosion>`: relative to lateral 
  sediment erosion
* :ref:`namsedim_consolidation <namsedim_consolidation>`: relative to sediment consolidation
* :ref:`namsedim_diffusion <namsedim_diffusion>`: relative to dissolved diffusion in sediment 
* :ref:`namsedim_bioturb <namsedim_bioturb>`: relative to bioturbation in sediment 
* :ref:`namsedim_morpho <namsedim_morpho>`: relative to morphodynamic
* :ref:`namtempsed <namtempsed>`: relative to temperature estimation in sediment 
  (only if !defined key_noTSdiss_insed)
* :ref:`namsedoutput <namsedoutput>`: parameters used for output results in the file sediment
* :ref:`namflocmod <namflocmod>`: parameters using for FLOCMOD module
  (active only if l_flocmod)
* :ref:`namdredging <namdredging>`: relative to dredging feature
  (see also: :ref:`Details on dredging effect <mustang_dredging_details>`)


Each namelist is described bellow with the description of each parameter.

.. _namsedim_init:

&namsedim_init: 

* **date_start_dyninsed**: starting date for dynamic processes in sediment
* **date_start_morpho**: starting date for morphodynamic processes 
* **l_unised**: set to .true. for a uniform bottom initialization,
  set to .false. to read initialisation from filerepsed file
* **filrepsed**: file path from which the model is initialized for 
  the continuation of a previous run or a non-uniform initialisation
  used if l_unised = .false.
* **hseduni**: initial uniform sediment thickness (m)
* **cseduni**: initial sediment concentration (kg/m3)
* **l_unised_adjust_hsed**: set to .true. if we want to adjust the sediment 
  thickness in order to be coherent with sediment 
  parameters (calculation of a new hseduni based on 
  cseduni, cvolmax values, and csed_ini of each sediment)
* **csed_mud_ini**: mud concentration into initial sediment (kg/m3)
  (if = 0. ==> csed_mud_ini = cfreshmud)
* **ksmiuni**: lower grid cell index in the sediment
* **ksmauni**: upper grid cell index in the sediment
* **sini_sed**: initial interstitial water uniform salinity (in the 
  sediment) (PSU)
* **tini_sed**: initial interstitial water uniform temperature (in 
  the sediment) (Celsius degree)
* **poro_mud_ini**: if key_MUSTANG_V2 only, initial porosity of mud 
  fraction
* **l_initsed_vardiss**: set to .true. if initialization of 
  dissolved variables, temperature and salinity in 
  sediment (will be done with concentrations in water 
  at bottom (k=1))

.. _namsedim_layer:

&namsedim_layer: 

* **l_dzsminuni**: set to .false. if dzsmin vary with sediment bed 
  composition, else dzsmin =  dzsminuni (used if key_MUSTANG_V2 only)
* **dzsminuni**: minimum sediment layer thickness (m) 
  (used if key_MUSTANG_V2 only)
* **dzsmin**: minimum sediment layer thickness (m)
* **dzsmax_bottom**: maximum thickness of bottom layers which result 
  from the fusion when ksdmax is exceeded (m)
* **l_dzsmaxuni**: if set to .true. dzsmax = dzsmaxuni , 
  if set to .false. then linearly computed in MUSTANG_sedinit
  from dzsmaxuni to dzsmaxuni/100 depending on water depth
* **dzsmaxuni**: uniform maximum thickness for the superficial sediment 
  layer (m), must be >0 
* **nlayer_surf_sed**: number of layers below the sediment surface
  that can not be melted (max thickness = dzsmax)
* **l_splitlayersurf**: boolean, set to .true. to split surface sediment
  layers for a regular, precise discretization at the surface when too
  thick (over nlayer_surf_sed layers below the surface); if .false., the
  excess is simply moved into one new layer above
* **k1HW97**: ref value k1HW97 = 0.07, parameter to compute active layer
  thickness :cite:p:`harris_approaches_1997` (key_MUSTANG_V2 only)
* **k2HW97**: ref value k2HW97 = 6.0, parameter to compute active layer 
  thickness :cite:p:`harris_approaches_1997` (key_MUSTANG_V2 only)
* **fusion_para_activlayer**: criterion cohesiveness for fusion in 
  active layer (key_MUSTANG_V2 only): 

  * 0: no fusion, 
  * = 1: frmudcr1, 
  * > 1: between frmudcr1 & frmudcr2


.. _namsedim_bottomstress:

&namsedim_bottomstress, this part combine :ref:`bottom stress <mustang_shearstress>`  
and :ref:`roughness <mustang_roughness>` parameters: 

* **l_z0seduni**: if true, z0seduni is used; if false z0sed is computed from 
  sediment diameter
* **z0seduni**: uniform bed roughness (m)
* **z0sedmud**: mud (i.e.minimum) bed roughness (m) (used only if l_unised is false)
* **z0sedbedrock**: bed roughness for bedrock (no sediment) (m) (used 
  only if l_unised is false)
* **l_tauskin_center**, if True, compute :math:`u^*` directly at (rho) location 
  (center of the cell) using immediate u,v components. This option use 4 points 
  of current components. If False, compute :math:`u^*` 
  components at (u,v) locations first and 
  then at the center of the cell. This option use 12 points of current 
  components.
* **l_tauskin_ubar** compute :math:`u^*` using ubar,vbar value instead of 
  bottom layer u,v values.
* **l_tauskin_upwind** depending on current direction, use only component 
  upwind (not combinable with **l_tauskin_center** == True). 
  This option use 8 to 12 points of current components.
* **l_fricwave**: if true the wave related friction factor is computed
  from wave orbital velocity and period; if false then fricwav namelist value is used
  (see :ref:`wave skin friction <mustang_waveskinfriction>`)
* **fricwav**: default value is 0.06, wave related friction factor (used 
  for bottom shear stress computation if l_fricwave is false)
* **l_z0hydro_coupl_init**: if true the evaluation of z0 hydro 
  depends on sediment composition at the beginning 
  of the simulation
* **l_z0hydro_coupl**: if true the evaluation of z0 hydro 
  depends on sediment composition along the run
* **coef_z0_coupl**: if l_z0hydro_coupl is true, 
  parameter to compute z0hydro in the first centimeter 
  z0hydro = coef_z0_coupl * sand diameter 
* **z0_hydro_mud**: if l_z0hydro_coupl is true, z0hydro if pure mud (m)
* **z0_hydro_bed**: if l_z0hydro_coupl is true, z0hydro if no sediment (m)


.. _namsedim_deposition:

&namsedim_deposition: 

* **cfreshmud**: prescribed fresh deposit concentration in kg/m3 
  (must be around 100 if consolidation 
  or higher (300-500 if no consolidation)
* **csedmin**: concentration of the upper layer under which there is 
  fusion with the underlying sediment cell (in kg/m3)
* **cmudcr**: critical relative concentration of the surface layer above 
  which no mixing is allowed with the underlying sediment (in kg/m3)
* **aref_sand**: reference height above sediment in meter. Used for computing of 
  sand deposit for sand extrapolation on water 
  column and correct sand transport, value by default = 0.02 
  correspond to Van Rijn experiments. **DO NOT CHANGED IF NOT EXPERT**. (
  see :ref:`Treatment of high settling velocities: SAND variables <mustang_highsettlingvelocities>`)
* **l_corflux**: boolean to activate correction on horizontal sand fluxes. (
  see :ref:`Treatment of high settling velocities: SAND variables <mustang_highsettlingvelocities>`)
* **cvolmaxsort**: maximum volumic concentration of sorted sand
* **cvolmaxmel**: maximum volumic concentration of mixed sediments
* **l_slipdeposit**: boolean to activate sliding (avalanching) fluxes for
  deposited sediment on steep slopes
  (see :ref:`sliding fluxes <mustang_slipdeposit>`)
* **slopefac**: slope effect multiplicative on sliding part of deposit
  (only if l_slipdeposit see :ref:`sliding fluxes <mustang_slipdeposit>`)


.. _namsedim_erosion:

&namsedim_erosion: 

* **activlayer**: active layer thickness (m)
* **frmudcr2**: critical mud fraction under which the behaviour is purely 
  sandy
* **coef_frmudcr1**: such that critical mud fraction under which sandy 
  behaviour (frmudcr1=min(coef_frmudcr1*d50 sand,frmudcr2))
* **x1toce_mud**: mud erosion parameter: 
  toce = x1_toce_mud*(relative mud concentration)**x2_toce_mud
* **x2toce_mud**: mud erosion parameter: 
  toce = x1_toce_mud*(relative mud concentration)**x2_toce_mud 
* **E0_sand_option**: choice of formulation for 
  E0_sand evaluation:

  * 0: E0_sand = E0_sand_Cst read in this namelist 
  * 1: E0_sand evaluated with :cite:t:`van_rijn_sediment_1984` formulation 
  * 2: E0_sand evaluated with erodimetry 
    (min(0.27,1000*d50-0.01)*toce**n_eros_sand)
  * 3: E0_sand evaluated with :cite:t:`wu_nonuniform_2014` formulation

* **E0_sand_Cst**: constant erosion flux for sand (used if E0_sand_option= 0) 
* **E0_sand_para**: coefficient used to modulate erosion flux for sand 
  (=1 if no correction )
* **n_eros_sand**: parameter for erosion flux for sand 
  (E0_sand*(tenfo/toce-1.)**n_eros_sand ).
  WARNING: choose parameters compatible with E0_sand_option 
  (example: n_eros_sand=1.6 for E0_sand_option=1)
* **E0_mud**: parameters for erosion flux for pure mud 
* **E0_mud_para_indep**: parameter to correct E0_mud in case of erosion 
  class by class in non cohesive regime (key_MUSTANG_V2 only)
* **n_eros_mud**: E0_mud*(tenfo/toce-1.)**n_eros_mud
* **ero_option**: choice of erosion formulation for mixing sand-mud.
  **These formulations are debatable and must be considered 
  carefully by the user. Other laws are possible and
  could be programmed.**

  * 0: pure mud behavior (for all particles and whatever 
    the mixture)
  * 1: linear interpolation between sand and mud 
    behavior, depend on proportions of the mixture
  * 2: formulation derived from that of :cite:t:`vareilles_2013`
  * 3: formulations proposed by :cite:t:`mengual_modelling_2017` with 
    exponential coefficients depend on proportions of the mixture

* **l_xexp_ero_cst**: set to .true. if xexp_ero estimated from 
  empirical formulation, depending on frmudcr1 (key_MUSTANG_V2 only)
* **xexp_ero**: used only if ero_option=3: adjustment on exponential 
  variation  (more brutal when xexp_ero high)
* **tau_cri_option**: ichoice of critical stress formulation 

  * 0: Shields
  * 1: :cite:t:`wu_nonuniform_2014`

* **tau_cri_mud_option_eroindep**: choice of mud critical stress formulation 

  * 0: x1toce_mud*cmudr**x2toce_mud
  * 1: toce_meansan if somsan>eps (else->case0)
  * 2: minval(toce_sand*cvsed/cvsed+eps) if >0 (else->case0)
  * 3: min( case 0; toce(isand2) ) (key_MUSTANG_V2 only)

* **l_eroindep_noncoh**: 

  * set to .true. in order to activate independant erosion for the different 
    sediment classes sands and muds  
  * set to .false. to have the mixture mud/sand eroded as in version 
    V1 (key_MUSTANG_V2 only)

* **l_eroindep_mud**: 

  * set to .true. if mud erosion independant for 
    sands erosion
  * set to .false. if mud erosion proportionnal to total sand
    erosion (key_MUSTANG_V2 only)

* **l_peph_suspension**: set to .true. if hindering / exposure 
  processes in critical shear stress estimate for suspension
  (key_MUSTANG_V2 only)


.. _namsedim_poro:

&namsedim_poro: 

* **poro_option**: choice of porosity formulation

  * 1: :cite:t:`wu_porosity_2017` (incompatible with consolidation))
  * 2: mix ideal coarse/fine packing 
    
* **poro_min**: minimum porosity below which consolidation is stopped
* **Awooster**: parameter of the formulation of :cite:t:`wooster_sediment_2008`
  for estimating porosity associated to the non-cohesive sediment
  see :cite:t:`cui_numerical_1996` ; ref value = 0.42
* **Bwooster**: parameter of the formulation of :cite:t:`wooster_sediment_2008`
  for estimating porosity associated to the non-cohesive sediment
  see :cite:t:`cui_numerical_1996` ; ref value = -0,458
* **Bmax_wu**: maximum portion of the coarse sediment 
  class participating in filling; ref value = 0.65

.. _namsedim_bedload:

&namsedim_bedload:  (key_MUSTANG_V2 only)

* **l_peph_bedload**: set to .true. if hindering / exposure processes
  in critical shear stress estimate for bedload
* **l_slope_effect_bedload**: set to .true. if accounting for slope 
  effects in bedload fluxes (Lesser formulation)
* **alphabs**: coefficient for slope effects (default coefficients 
  :cite:t:`lesser_development_2004`, alphabs = 1.)
* **alphabn**: coefficient for slope effects (default coefficients 
  :cite:t:`lesser_development_2004`, default alphabn is 1.5 but can be higher, 
  until 5-10 (Gerald Herling experience))
* **hmin_bedload**: no bedload in u/v directions if 
  h0+ssh <= hmin_bedload in neighbouring cells
* **l_fsusp**: limitation erosion fluxes of non-coh sediment in case 
  of simultaneous bedload transport, according to Wu & Lin 
  formulations. Set to .true. if erosion flux is fitted to total transport 
  should be set to .false. if E0_sand_option=3 (Wu & Lin)

.. _namsedim_lateral_erosion:

&namsedim_lateral_erosion:  (see :ref:`Lateral erosion <mustang_lateralerosion>`)

* **l_erolat**: et to .true in order to activate lateral erosion
* **coef_erolat**: slope effect multiplicative factor 
* **coef_tauskin_lat**: parameter to evaluate the lateral stress as a 
  function of the average tangential velocity on the vertical
* **l_erolat_wet_cell**: set to .true in order to take into account 
  wet cells in lateral erosion
* **htncrit_eros**: critical water height so as to prevent erosion under 
  a given threshold (note that the threshold value is different for 
  flooding or ebbing, cf. :cite:t:`hibma_2004` page 78)

.. _namsedim_consolidation:

&namsedim_consolidation: 

* **l_consolid**: set to .true. if sediment consolidation is 
  accounted for
* **dt_consolid**: time step for consolidation processes in sediment 
  (will use in fact the min between dt_consolid, dt_diffused 
  if l_diffused, dt_bioturb if l_bioturb)
* **subdt_consol**: sub time step for consolidation processes in sediment
  (< or = min(dt_consolid, ..))(will use in fact the min 
  between subdt_consolid, subdt_bioturb if l_bioturb)
* **csegreg**: DO NOT CHANGE VALUE if not expert, default 250.0
* **csandseg**: DO NOT CHANGE VALUE if not expert, default 1250.0
* **xperm1**: parameter to compute permeability
  permeability=xperm1*d50*d50*voidratio**xperm2
* **xperm2**: parameter to compute permeability
  permeability=xperm1*d50*d50*voidratio**xperm2
* **xsigma1**: parameter used in :cite:t:`merckelbach_equations_2004` 
  formulation. DO NOT CHANGE VALUE if not expert, default 6.0e+05
* **xsigma2**: real, parameter used in :cite:t:`merckelbach_equations_2004`
  formulation. DO NOT CHANGE VALUE if not expert, default 6


.. _namsedim_diffusion:

&namsedim_diffusion: 

* **l_diffused**: set to .true. if taking into account dissolved 
  diffusion in sediment and at the water/sediment interface
* **dt_diffused**: time step for diffusion processes in sediment 
  (will use in fact the min between dt_diffused, dt_consolid 
  if l_consolid, dt_bioturb if l_bioturb)
* **choice_flxdiss_diffsed**: choice for expression of dissolved 
  fluxes at sediment-water interface

  * 1: Fick law: gradient between Cv_wat at dz(1)/2
  * 2: Fick law: gradient between Cv_wat at distance epdifi

* **xdifs1**: diffusion coefficients within the sediment
* **xdifsi1**: diffusion coefficients at the water sediment interface
* **epdifi**: diffusion thickness in the water at the sediment-water 
  interface
* **fexcs**: factor of eccentricity of concentrations in vertical fluxes 
  evaluation (.5 a 1) (numerical scheme for dissolved 
  diffusion/advection(by consol) in sediment) 

.. _namsedim_bioturb:

&namsedim_bioturb: 

* **l_bioturb**: set to .true. if taking into account particulate 
  bioturbation (diffusive mixing) in sediment
* **l_biodiffs**: set to .true. if taking into account dissolved 
  bioturbation diffusion in sediment
* **dt_bioturb**: time step for bioturbation processes in sediment 
  (will use in fact the min between dt_bioturb, dt_consolid 
  if l_consolid, dt_diffused if l_diffused)
* **subdt_bioturb**: sub time step for bioturbation processes in sediment 
  (< or = min(dt_bioturb, ..)) (will use in fact the min 
  between subdt_bioturb, subdt_consolid if l_consolid)
* **xbioturbmax_part**: max particular bioturbation coefficient by 
  bioturbation Db (in surface)
* **xbioturbk_part**: coef (slope) for part. bioturbation coefficient 
  between max Db at sediment surface and 0 at bottom
* **dbiotu0_part**: max depth beneath the sediment surface below which 
  there is no bioturbation
* **dbiotum_part**: sediment thickness where the part-bioturbation 
  coefficient Db is constant (max)
* **xbioturbmax_diss**: max diffusion coeffient by biodiffusion Db 
  (in surface)
* **xbioturbk_diss**: coef (slope) for biodiffusion coefficient between 
  max Db at sediment surface and 0 at bottom
* **dbiotu0_diss**: max depth beneath the sediment surface below which 
  there is no bioturbation
* **dbiotum_diss**: sediment thickness where the  
  diffsolved-bioturbation coefficient Db is constant (max)
* **frmud_db_min**: mud fraction limit (min) below which there is no 
  Biodiffusion
* **frmud_db_max**: mud fraction limit (max)above which the biodiffusion 
  coefficient Db is maximum (muddy sediment)

.. _namsedim_morpho:

&namsedim_morpho: 

* **l_morphocoupl**: set to .true if coupling module morphodynamic, see
  :ref:`Morphodynamic <mustang_morphodynamic>`
* **MF**: morphological factor: multiplication factor for 
  morphological evolutions, equivalent to a "time acceleration" 
  (morphological evolutions over a MF*T duration are assumed to be 
  equal to MF * the morphological evolutions over T). 
* **dt_morpho**: time step for morphodynamic (s)
* **l_MF_dhsed**: 

  * set to .true. if morphodynamic applied with sediment height variation 
    amplification
  * set to .false. if morphodynamic is applied with erosion/deposit fluxes 
    amplification

.. _namtempsed:

&namtempsed: (only if !defined key_noTSdiss_insed)

* **mu_tempsed1**: parameters used to estimate thermic diffusitiy
  function of mud fraction 
* **mu_tempsed2**: parameters used to estimate thermic diffusitiy
  function of mud fraction 
* **mu_tempsed3**: parameters used to estimate thermic diffusitiy
  function of mud fraction 
* **epsedmin_tempsed**: sediment thickness limits for estimation heat  
  loss at bottom, if hsed < epsedmin_tempsed: heat loss 
  at sediment bottom = heat flux a sediment surface
* **epsedmax_tempsed**: sediment thickness limits for estimation heat 
  loss at bottom, if hsed > epsedmax_tempsed: heat loss 
  at sediment bottom = 0.


.. _namsedoutput:

&namsedoutput: 

* **l_outsed_nb_lay_sed**: boolean, set to true to output the number of sediment 
  layers (upper sediment layer index named ksma)
* **l_outsed_hsed**: boolean, set to true to output sediment height (m)
* **l_outsed_dzs**: boolean, set to true to output sediment layer thickness (m)
* **l_outsed_temp_sed**: boolean, set to true to output temperature in sediment 
  layers
* **l_outsed_salt_sed**: boolean, set to true to output salinity in sediment 
  layers
* **l_outsed_cv_sed**: boolean, set to true to output concentration of sediment 
  class (kg/m3). Note that if in substance namelist 
  l_out_subs_n boolean of the class is set to false, 
  the corresponding variable is not outputed
* **l_outsed_ws**: boolean, set to true to output settling welocity of sediment 
  class (m/s). Note that it is not outputed for gravels, sands 
  andif l_out_subs_n boolean of the class is set to false 
  in substance namelist 
* **l_outsed_z0sed**: boolean, set to true to output skin roughness length (m)
* **l_outsed_z0hydro**: boolean, set to true to output hydrodynamic roughness 
  length (m)
* **l_outsed_tauskin**: boolean, set to true to output total bottom shear 
  stress (N/m2)
* **l_outsed_tauskin_cw**: boolean, set to true to output current bottom shear 
  stress and wave bottom shear stress (N/m2)
* **l_outsed_poro**: boolean, set to true to output porosity of sediment layers
* **l_outsed_toce**: boolean, set to true to output critical shear stress for 
  each sediment class. Note that if in substance namelist 
  l_out_subs_n boolean of the class is set to false, 
  the corresponding variable is not outputed
* **l_outsed_flx_s2w_w2s**: boolean, set to true to output erosion fluxes and 
  deposition fluxes (kg/m-2)
* **l_outsed_frmudsup**: boolean, set to true to output mud fraction in the 
  interface sediment/water layer
* **l_outsed_dzs_ksmax**: boolean, set to true to output the 
  interface sediment/water layer thickness (m)
* **l_outsed_pephm_fcor**: boolean, set to true to output the hindering exposure
  factor on critical shear stress for each class
* **l_outsed_theoric_active_layer**: boolean, set to true to output theoretical 
  active layer thickness according Harris and
  Wiberg 1997
* **l_outsed_ero_details**: boolean, set to true to output time elapsed in the 
  cohesive/non-cohesive erosion regime and part of 
  erosion iterations in each regime
* **l_outsed_bedload**: boolean, set to true to output beadload components on 
  x and y axis (kg/m/s) and divergence of bedload fluxes
* **l_outsed_fsusp**: boolean, set to true to output the fraction of transport 
  in suspension
* **l_outsed_consolidation**: boolean, set to true to output consolidation 
  variables
* **choice_nivsed_out**: choice of saving output 

  * 1: all the layers (ksdmin to ksdmax) are saved 
    (k=1: bottom layer) (nk_nivsed_out, ep_nivsed_out,
    epmax_nivsed_out are not used)
  * 2: only save the nk_nivsed_out surficial layers  
    (k=1: layer most bottom) 
  * 3: each layers from sediment surface are saved till the 
    thickness epmax_nivsed_out (which must be non zero 
    and > dzsmax (k=1: bottom layer) )
    This option is not recommended if l_dzsmaxuni=.False.
  * 4: 1 to 5 layers of constant thickness are saved; thickness
    are selected with ep_nivsed_out and concentrations are 
    interpolated to describe the sediment thickness
    (k=1: surface layer) the thickness of the bottom layer 
    (nk_nivsed_out+1) will vary depending on the total 
    thickness of sediment in the cell

* **nk_nivsed_out**: number of saved sediment layers 

  * unused if choice_nivsed_out = 1                     
  * <ksdmax if choice_nivsed_out = 2, 
  * unused if choice_nivsed_out = 3
  * <6 if choice_nivsed_out = 4, 

* **ep_nivsed_out()**: 5 values of sediment layer thickness (mm), 
  beginning with surface layer (used if choice_nivsed_out=4)
* **epmax_nivsed_out**: maximum thickness (mm) for output each layers of 
  sediment (used if choice_nivsed_out=3). 
  Below the layer which bottom level exceed this thickness, 
  an addition layer is an integrative layer till bottom

.. _namflocmod:

&namflocmod:

* **l_flocmod**: boolean, set to .true. to activate the FLOCMOD
  flocculation module for mud settling velocity
* **l_ADS**: set to .true. if aggregation by differential settling
* **l_ASH**: set to .true. if aggregation by shear
* **l_COLLFRAG**: set to .true. if fragmentation by collision
* **f_dp0**: primary particle size (default 4.e-6 m)
* **f_nf**: fractal dimension (default 2.0, usual range from 1.6 to 2.8)
* **f_nb_frag**: nb of fragments of equal size by shear fragmentation  
  (default 2.0 as binary fragmentation)
* **f_alpha**: flocculation efficiency parameter (default 0.15)
* **f_beta**: floc break up parameter (default 0.1)
* **f_ater**: ternary fragmentation factor: proportion of flocs 
  fragmented as half the size of the initial binary fragments 
  (0.0 if full binary fragmentation, 0.5 if ternary fragmentation)
* **f_ero_frac**: floc erosion (% of floc mass eroded) (default 0.05)
* **f_ero_nbfrag**: nb of fragments produced by erosion (default 2.0)
* **f_ero_iv**: fragment class (mud variable index corresponding to the 
  eroded particle size - typically 1)
* **f_mneg_param**: negative mass after flocculation/fragmentation 
  allowed before redistribution (default 0.001 g/l)
* **f_dmin_frag**: minimum diameter for fragmentation 
  (default 10e-6 microns)
* **f_cfcst**: fraction of mass lost by flocs if fragmentation by 
  collision .. (default: =3._rsh/16._rsh)
* **f_fp**: relative depth of inter particle penetration  
  (default =0.1) :cite:p:`mcanally_aggregation_1999`
* **f_fy**: floc yield strength  (default= 1.0e-10) :cite:p:`winterwerp_flocculation_2002`
* **f_collfragparam**: fraction of shear aggregation leading to 
  fragmentation by collision (default 0.0, must be less 
  than 1.0)


.. _namdredging:

&namdredging: Namelist relative to dredging effect (see also: 
:ref:`Details on dredging effect <mustang_dredging_details>`)

* **dredging_location_file**: input netcdf file path containing :

  * dredging areas location and name 
  * dumping area location and name

  Note that in case of overlapping dredging areas, the deepest one is chosen
  during the simulation

* **dredging_settings_file**: parameters input file path containing association 
  between dredging area and dumping area and level limit for dredging
* **dredging_out_file**: output netcdf file path containing for every sediment 
  class and every dredging area the cummulation mass dredged
* **dredging_dumping_layer**: water layer where the mud and sand are dumped 
  (gravel are directly in deposit). Must be an integer between 1 and the number 
  of layer in water.
* **dredging_dt**: dredging time step (in seconds)
* **dredging_dt_out**: dredging output time step (in seconds, must be greater 
  than dredging_dt)


.. _mustang_init_file: 

Input file: Initialization of the sediment cover
*************************************************

If the initialization of sediment bed is not uniform ( spatially and vertically), 
the sediment cover is read from a netcdf file 
(see :ref:`Initialization <mustang_initialization>` for more details).

This netcdf file path is given in 
:ref:`MUSTANG namelist &namsedim_init <namsedim_init>` as follow: 

::

              filrepsed='./repsed.nc'


The netcdf file needs to have the concentration values under the 
names *NAME_sed*, with NAME corresponding to the names defined in the 
:ref:`SUBSTANCE namelist <substance_nml>`. 
The number of vertical levels (ksmi, ksma) and the layer thickness (DZS) also 
need to be defined. 
The file structure is similar to the RESTART netcdf file, and a CROCO RESTART 
file can be used here.
       
Header of an example sediment cover file: 

::

    dimensions:
         ni = 821 ;
         nj = 623 ;
         time = UNLIMITED ; // (1 currently)
             level = 10 ;
             variables:
         double latitude(nj, ni) ;
         double longitude(nj, ni) ;
         double time(time) ;
         double level(level) ;
         double ksmi(time, nj, ni) ;
         double ksma(time, nj, ni) ;
         double DZS(time, level, nj, ni) ;
         double temp_sed(time, level, nj, ni) ;
         double salt_sed(time, level, nj, ni) ;
         double GRAV_sed(time, level, nj, ni) ;
         double SAND_sed(time, level, nj, ni) ;
         double MUD1_sed(time, level, nj, ni) ;


If the dredging feature is used, this file must contains another variable
calle dredg_hsed_init containing the initial sediment height to be able to 
retrieve bed rock position even in morphostatic simulation.

In this case, the header of a sediment cover file is: 

::

    dimensions:
         ni = 821 ;
         nj = 623 ;
         time = UNLIMITED ; // (1 currently)
             level = 10 ;
             variables:
         double latitude(nj, ni) ;
         double longitude(nj, ni) ;
         double time(time) ;
         double level(level) ;
         double ksmi(time, nj, ni) ;
         double ksma(time, nj, ni) ;
         double DZS(time, level, nj, ni) ;
         double temp_sed(time, level, nj, ni) ;
         double salt_sed(time, level, nj, ni) ;
         double GRAV_sed(time, level, nj, ni) ;
         double SAND_sed(time, level, nj, ni) ;
         double MUD1_sed(time, level, nj, ni) ;
         double dredg_hsed_init(time, nj, ni) ;



.. _mustang_wave_file: 

Input file: Wave 
****************

If cpp keys **WAVE_OFFLINE** and **MUSTANG** are activated, a netcdf file must 
be given in CROCO input file **croco.nml** as follow: 

::

  &croco_wave_offline
    wave_file = "wave.nc"
  /


Significant wave height, wave period, wave direction and bottom orbital velocity 
are read in this netcdf file. Note that the significant wave height 
(or wave amplitude) has to be given as for now but is not used to 
compute the bed shear stress. 

The netcdf file should have a temporal window at leats covering the simulation 
period. Temporal interpolation are made between
each time step in the file. 
**If your configuration contains wetting-drying effect, be careful with values 
on land, do not put negative values**. We advice you to put 0. for hs, dir and 
ubr and 10 for t01 (to avoid division by zero). 


Header of an example wave file: 

::

    dimensions:
        wwv_time = UNLIMITED ; // (25 currently)
        eta_rho = 132 ;
        xi_rho = 182 ;
    variables:
        double dir(wwv_time, eta_rho, xi_rho) ;
            dir:_FillValue = 0s ;
        double hs(wwv_time, eta_rho, xi_rho) ;
            hs:_FillValue = 0s ;
        double t01(wwv_time, eta_rho, xi_rho) ;
            t01:_FillValue = 10s ;
        double ubr(wwv_time, eta_rho, xi_rho) ;
            ubr:_FillValue = 0s ;
        double uubr(wwv_time, eta_rho, xi_rho) ;
            uubr:_FillValue = 0s ;
        double vubr(wwv_time, eta_rho, xi_rho) ;
            vubr:_FillValue = 0s ;
        double wwv_time(wwv_time) ;


.. _mustang_river_file: 

Input file: Solid discharge in rivers
*************************************

If cpp keys **PSOURCE_NCFILE** and **PSOURCE_NCFILE_TS** are activated, a netcdf 
file must be given in CROCO input file **croco.nml:** as follow: 

::

  &croco_psource
    psource_Nsrc = 2
  /

  &croco_psource_ncfile_data
    psource_qbarname = "psource.nc"
    ! Loire 
    psource_Isrc(   1) =   167, psource_Jsrc(   1) =    56, psource_Dsrc(   1) =     0, psource_qbardir(   1) =    -1 
    ! Vilaine_arzal
    psource_Isrc(   2) =    91, psource_Jsrc(   2) =    99, psource_Dsrc(   2) =     0, psource_qbardir(   2) =    -1
  /

  &croco_psource_tracer
    psource_Lsrc(1,1) = T
    psource_Lsrc(1,2) = T
    psource_Lsrc(1,3) = T
    psource_Lsrc(1,4) = T
    psource_Lsrc(1,5) = T
    psource_Lsrc(2,1) = T
    psource_Lsrc(2,2) = T
    psource_Lsrc(2,3) = T
    psource_Lsrc(2,4) = T
    psource_Lsrc(2,5) = T
    psource_Tsrc0(1,1) = 20.0
    psource_Tsrc0(1,2) = 15.0
    psource_Tsrc0(1,3) = 0.
    psource_Tsrc0(1,4) = 0.
    psource_Tsrc0(1,5) = 0.
    psource_Tsrc0(2,1) = 20.0
    psource_Tsrc0(2,2) = 15.0
    psource_Tsrc0(2,3) = 0.
    psource_Tsrc0(2,4) = 0.
    psource_Tsrc0(2,5) = 0.
  /



This file is in netcdf format. It reads the concentration values 
(T,S and sediment) in get_psource_ts.F.

The name of sediment variable must match the name chosen in 
:ref:`SUBSTANCE namelist <substance_nml>`, in the example below: MUD1.

Header of an example source file: 

::

        dimensions:
            qbar_time = 7676 ;
            n_qbar = 6 ;
            runoffname_StrLen = 30 ;
            temp_src_time = 8037 ;
            salt_src_time = 8037 ;
            MUD1_src_time = 7676 ;
                variables:
            double qbar_time(qbar_time) ;
                qbar_time:long_name = "runoff time" ;
                qbar_time:units = "days" ;
                qbar_time:cycle_length = 0 ;
                qbar_time:long_units = "days since 1900-01-01" ;
            double Qbar(n_qbar, qbar_time) ;
                Qbar:long_name = "runoff discharge" ;
                Qbar:units = "m3.s-1" ;
            char runoff_name(n_qbar, runoffname_StrLen) ;
            double temp_src_time(temp_src_time) ;
                temp_src_time:cycle_length = 0 ;
                temp_src_time:long_units = "days since 1900-01-01" ;
            double salt_src_time(salt_src_time) ;
                salt_src_time:cycle_length = 0 ;
                salt_src_time:long_units = "days since 1900-01-01" ;
            double temp_src(n_qbar, temp_src_time) ;
                temp_src:long_name = "runoff temperature" ;
                temp_src:units = "Degrees Celcius" ;
            double salt_src(n_qbar, salt_src_time) ;
                salt_src:long_name = "runoff salinity" ;
                salt_src:units = "psu" ;
            double MUD1_src_time(MUD1_src_time) ;
                MUD1_src_time:long_name = "runoff time" ;
                MUD1_src_time:units = "days" ;
                MUD1_src_time:long_units = "days since 1900-01-01" ;
            double MUD1_src(n_qbar, MUD1_src_time) ;

.. _mustang_submassbalance_inputfile: 

Input file: submassbalance definition of borders and budget areas
*****************************************************************

The name of this file is set in  :ref:`nmlsubmassbalance <nmlsubmassbalance>`.

This feature permits to compute mass fluxes and/or budget during the simulation
on areas (closed domain) or passing though boundaries (open domain). (see also:
:ref:`Details on submassbalance computation<mustang_submassbalance_details>`)

Boundaries are defined by several contiguous segments S-N and/or W-E with
any number of segments and any direction (S-N or N-S, WE or E-W).

An example of submassbalance input file is :

::

        *****
        1
        test
        F
        2
        10 100 45 N
        100 45 60 E
        *****
        2
        test2
        T
        4
        50 60 50 S
        60 50 80 E
        60 50 80 N
        50 80 50 W
        *****


Each segment is separate by a line (here containing ```*****```). 

Then the file contains :

* the number of the border
* the name of the border
* a boolean set to True if the border is a closed polygon
* the number of segment of the border
* the list of segment border (number of lines correspond to the number of 
  segment of the border)

::

        *****
        1                 ! number of the border
        test              ! name of the border
        F                 ! boolean set to true for closed domain
        2                 ! number of segment of the border
        10 100 45 N       ! segment description
        100 45 60 E       ! segment description
        *****
        ...


Each segment is characterized by 3 indices and a letter N, S, W or E 
to determine whether this border is a north, south, west or east segment 
of the sub-domain.

For north and south segments, the 3 indices are i_start i_end j.

For west and east segments, the 3 indices are i j_start j_end.

.. figure:: figures/mustang/submassbalance_lines_def.png
    :width: 16cm
    :align: center

Open boundaries are assigned FIRST and closed boundaries next.

For an open boundary, E,W,S,N give the direction of flow.

For a closed sub-domain: “East” segments are borders placed at the 
east of the closed area. “South” segments are borders placed at the 
south of the area etc... Budgets are computed only inside sub-domains 
surrounded by closed boundaries.

.. figure:: figures/mustang/submassbalance_ex.png
    :width: 16cm
    :align: center


You can verify your domains masks in the output file see 
:ref:`mustang_submassbalance_outputfile <mustang_submassbalance_outputfile>`.



Output options
**************

Outputs for sediment variables are written directly by CROCO or XIOS. 

Two options are available :

* Classic Netcdf outputs
* XIOS output

Classic Netcdf CROCO output
^^^^^^^^^^^^^^^^^^^^^^^^^^^

Classic Netcdf CROCO output can be used to have MUSTANG variables.

The selection is done by the :ref:`namsedoutput <namsedoutput>` namelist.

Note that if l_out_subs_n boolean of the class is set to false in 
:ref:`SUBSTANCE namelist <substance_nml>` the corresponding variables 
are not output.


XIOS Outputs
^^^^^^^^^^^^

XIOS (#define XIOS) can be configured to output the same variables as the 
classic netcdf output.

Here is an example of a .xml field file for a case with four sediments classes
named: GRAV, SAND, MUD and MUD2 for the preselected output booleans in 
:ref:`namsedoutput <namsedoutput>` namelist. 
The id of each field has to be coherent with the given name of sediment.

::

      <field id="GRAV" long_name="Sediment concentration in the water column" unit="g/l" grid_ref="rho_3D" />
      <field id="SAND" long_name="Sediment concentration in the water column" unit="g/l" grid_ref="rho_3D"/>
      <field id="MUD" long_name="Sediment concentration in the water column" unit="g/l" grid_ref="rho_3D" />
      <field id="MUD2" long_name="Sediment concentration in the water column" unit="g/l" grid_ref="rho_3D" />
      <field id="GRAV_sed" long_name="Sediment concentration in the seabed" unit="g/l" grid_ref="b_3D"/>
      <field id="SAND_sed" long_name="Sediment concentration in the seabed" unit="g/l" grid_ref="b_3D"/>
      <field id="MUD_sed" long_name="Sediment concentration in the seabed" unit="g/l" grid_ref="b_3D"/>
      <field id="MUD2_sed" long_name="Sediment concentration in the seabed" unit="g/l" grid_ref="b_3D"/>
      <field id="temp_sed" long_name="Temperature in the seabed" unit="Celsius" grid_ref="b_3D"/>
      <field id="salt_sed" long_name="Salinity in the seabed" unit="PSU" grid_ref="b_3D"/>
      <field id="dzs" long_name="Sediment layer thickness" unit="m" grid_ref="b_3D"/>
      <field id="z0sed" long_name="Skin roughness length" unit="m"/>
      <field id="z0hydro" long_name="Hydrodynamic roughness length" unit="m"/>
      <field id="tauskin" long_name="Total bottom shear stress" unit="N meter-2"/>
      <field id="tauskin_c" long_name="Current-induced bottom shear stress" unit="N meter-2"/>
      <field id="tauskin_w" long_name="Wave-induced bottom shear stress" unit="N meter-2"/>
      <field id="hsed" long_name="Bottom thickness" unit="m"/>
      <field id="ksma" long_name="Upper sediment layer index" unit="no unit"/>

Other fields are available depending on :ref:`namsedoutput <namsedoutput>`
namelist and activation of CPP key #key_MUSTANG_V2 :

* settling velocities for sediment of type MUD if l_outsed_ws is set to True :

  ::

      <field id="MUD_ws" long_name="Settling velocity" unit="m/s" grid_ref="rho_3D" />

* critical shear stress if l_outsed_toce is set to True :

  ::

      <field id="MUD_toce" long_name="critical shear stress" unit="N/m2"/>


* erosion and deposition fluxes if l_outsed_flx_s2w_w2s is set to True :

  ::

      <field id="MUD_flx_s2w" long_name="erosion flux" unit="kg.m-2"/>
      <field id="MUD_flx_w2s" long_name="deposition flux" unit="kg.m-2"/>
      <field id="flx_s2w_noncoh" long_name="erosion flux of non-cohesive sediments (sum: isand1 to isand2)" unit="kg.m-2"/>
      <field id="flx_w2s_noncoh" long_name="deposition flux of non-cohesive sediments (sum: isand1 to isand2)" unit="kg.m-2"/>
      <field id="flx_s2w_coh" long_name="erosion flux of cohesive sediments (sum: imud1 to imud2)" unit="kg.m-2"/>
      <field id="flx_w2s_coh" long_name="deposition flux of cohesive sediments (sum: imud1 to imud2)" unit="kg.m-2"/>



* mud fraction in the upper sediment layer if l_outsed_frmudsup is set to True :

  ::

      <field id="frmudsup" long_name="mud fraction in the ksmax layer" unit="no unit"/>

* layer thickness in the upper sediment layer if l_outsed_dzs_ksmax is set to True :

  ::

      <field id="dzs_ksmax" long_name="layer thickness at sediment surface" unit="m"/>

* if #key_MUSTANG_V2: 

  * if l_outsed_pephm_fcor is set to True :

    ::

        <field id="SAND_pephm_fcor" long_name="Hindering exposure factor on toce" unit="no unit"/>
      
  * if l_outsed_theoric_active_layer is set to True :

    ::

        <field id="theoric_active_layer" long_name="Theoretical active layer thickness Harris and Wiberg 1997" unit="m"/>

  * if l_outsed_ero_details is set to True :

    ::

        <field id="tero_noncoh" long_name="time elapsed in the non-cohesive erosion regime" unit="h"/>
        <field id="tero_coh" long_name="time elapsed in the cohesive erosion regime" unit="h"/>
        <field id="pct_iter_noncoh" long_name="part of erosion iterations in the non-cohesive regime" unit="percent"/>
        <field id="pct_iter_coh" long_name="part of erosion iterations in the cohesive regime" unit="percent"/>
        <field id="niter_ero" long_name="number of iterations in sed_erosion during time step" unit="no unit"/>


* if #key_MUSTANG_V2 and l_outsed_bedload :

  ::

    <field id="SAND_flx_bx" long_name="Bedload flux along x-axis" unit="kg/m/s"/>
    <field id="SAND_flx_by" long_name="Bedload flux along y-axis" unit="kg/m/s"/>
    <field id="SAND_bil_bedload" long_name="Divergence of bedload flux" unit="kg.m-2"/>
    <field id="SAND_fsusp" long_name="fraction of transport in suspension" unit="no unit"/>
    <field id="flx_bx_int" long_name="Total bedload flux along x-axis" unit="kg/m/s"/>
    <field id="flx_by_int" long_name="Total bedload flux along y-axis" unit="kg/m/s"/>
    <field id="bil_bedload_int" long_name="Divergence of total bedload flux" unit="kg.m-2"/>

* if l_outsed_consolidation and l_dyn_insed :

  ::

      <field id="loadograv" long_name="excess of interstitial water pressure in the middle of the layer" unit="-" grid_ref="b_3D"/>
      <field id="sigmadjge" long_name="sigma unseparated (without the share of water)" unit="-" grid_ref="b_3D"/>
      <field id="sigmapsg" long_name="effective stress (transmitted from grain to grain)" unit="-"grid_ref="b_3D"/>
      <field id="stateconsol" long_name="state of consolidation indicator" unit="-" grid_ref="b_3D"/>
      <field id="permeab" long_name="permeability" unit="-" grid_ref="b_3D"/>
      <field id="hinder" long_name="shackling sand / gravel between 0 and 1'" unit="-" grid_ref="b_3D"/>
      <field id="sed_rate" long_name="advection speed of mud particles" unit="-" grid_ref="b_3D"/>
      <field id="dtsdzs" long_name="dtsdzs" unit="-" grid_ref="b_3D"/>



.. _available_cppkeys:

Available CPP keys
******************

The compulsory CPP keys to use MUSTANG in CROCO:

* **MUSTANG**: activate module MUSTANG
* **SUBSTANCE**: activate module SUBSTANCE  
* **SALINITY**: needed for SUBSTANCE 
* **TEMPERATURE**: needed for SUBSTANCE 
* **USE_CALENDAR**: needed for MUSTANG, issue with MUSTANG coupling timing 
  otherwise 
* **key_noTSdiss_insed**: temperature, salinity and others dissolved variables 
  are not computed in sediment. 
  They have constant values and no fluxes of dissolved variables between water 
  and sediment are computed.
* **key_nofluxwat_IWS**: no exchange water fluxes between water and sediment 
  (recommended if key_noTSdiss_insed).

The optional CPP keys, to choose processes or version:

* **key_MUSTANG_V2**: to use MUSTANG in V2, without this key, the version V1 
  is used 
* **MORPHODYN**: to activate morphodynamic 
  (**l_morphocoupl** must also be set to .true, see 
  :ref:`Morphodynamic <mustang_morphodynamic>`)
* **SED_DENS**: to activate the effect of suspended sediment on the density, 
  see :ref:`Effect on density <mustang_sed_dens>`
* **WAVE_OFFLINE**: to use wave in bed shear stress computation,
  see :ref:`wave skin friction <mustang_waveskinfriction>`
* **PSOURCE_NCFILE** and **PSOURCE_NCFILE_TS**: to read solid discharge in
  river from netcdf files


.. _technicaldocumentation:

MUSTANG technical documentation
-------------------------------

Overall architecture of the module
**********************************

To compute sediment behavior, MUSTANG execute the steps :

* :ref:`Initialization <mustang_initialization>` of sediment variables from 
  input files
* :ref:`Temporal loop <mustang_temporal_loop>` with a sequence of forcing update, 
  erosion phase, exchange between sediment and water, deposition phase, 
  morphodynamic update and call to output feature

MUSTANG module is integrated into CROCO code. It is composed of elements 
added to the existing code in a MUSTANG directory. The interface between the 
sedimentary module and the hydrodynamic code is done via :

* plug_MUSTANG_CROCO.F90 which makes the 4 main subroutines available to the 
  rest of the code :

  * mustang_init_main: initialization
  * mustang_update_main: update of forcing and erosion phase
  * mustang_deposition_main: deposition phase
  * mustang_morpho_main: to apply morphodynamic

* modification of CROCO files :

  * Initialization in main.F
  * Main calls in step.F
  * Treatment of settling and sediment/water exchanges in step3d_t.F
  * Input features in read_inp.F
  * Output features in: XIOS/send_xios_diags.F, OCEAN/wrt_his.F,
    OCEAN/wrt_rst.F, OCEAN/wrt_sta.F, OCEAN/nc_sta.h, 
    OCEAN/ncscrum.h, OCEAN/nf_read.h, OCEAN/fillvalue.F, step_sta.F, sta.h
  * Wave forcing in OCEAN directory in files:  forces.h, get_vbc.F, get_wwave.F,
    init_arrays.F, init_scalars.F
  * Test cases in OCEAN/ana_grid.F and OCEAN/ana_initial.F
  * Compilation and dimension in OCEAN directory in files:  Makefile, 
    jobcomp, param.h, cppdefs.h, cppdefs_dev.h


Roughly, all sediment calculations are done in the MUSTANG fortran files, 
except for the advection part which is intimately linked to step3d_t.F.
Modifications in CROCO files are mostly for I/O features or test cases
analytical forcing.


.. _mustang_initialization:

Initialization
**************

The initialization must be done for water column variables and sediment bed 
variables.

In the water column, the initialization is done from  initial file if provided 
(see hydrodynamic code).
If there is no initial file, the water concentrations are initialized
from uniform value in :ref:`SUBSTANCE namelist <substance_nml>`.

To initialize the sediment cover, two options are available :

* Uniform sediment cover

  In paraMUSTANG*.txt: ::

      l_unised = .true.  ! boolean set to true for a uniform bottom initialization
      hseduni = 0.03     ! initial uniform sediment thickness(m)
      cseduni= 1500.0    ! initial sediment concentration
      csed_mud_ini = 550.0  ! mud concentration into initial sediment (if = 0. ==> csed_mud_ini = cfreshmud)
      ksmiuni = 1        ! lower grid cell indices in the sediment
      ksmauni = 10       ! upper grid cell indices in the sediment

  And then, the fraction of each sediment variable in the seafloor is 
  defined with *cini_sed_n()* in parasubsance_MUSTANG.txt

* Read the sediment cover from a netcdf file (format of a RESTART file, 
  see :ref:`input file for sediment cover <mustang_init_file>`)


.. warning :: 

    * The restarts are not *perfect* restarts. To do a perfect restart, you will 
      need to save the erosion and deposition fluxes in a restart file, as was 
      done in MARS3D (cf. subroutine sed_outsaverestart in sed_MUSTANG_CROCO.F90). 
      This has not been implemented yet.


.. _mustang_temporal_loop:

Temporal loop
*************

In the temporal loop of CROCO model, the main calls to MUSTANG routines are in 
step3D_t_thread.

::

           call prestep3D_thread()
           call step2d_thread()
           call step3D_uv_thread()
           call step3D_t_thread()
           ----> call mustang_update_main()
           ----> call step3d_t
           -----------------> #  include "t3dmix_tridiagonal_settling.h"
           ----> CALL mustang_deposition_main
           ----> CALL mustang_morpho_main


The erosion and deposition phases are sequenced at each time step:

* erosive phase is treated before the call to step3d_t 
  (treatment of vertical advection). 
  This phase contains: 

  * calculation of the :ref:`roughness <mustang_roughness>` and :ref:`bottom shear stress <mustang_shearstress>`, 
  * calculation of the :ref:`erosion fluxes <mustang_erosionfluxes>` for each class 
  * evolution of the sedimentary bed from erosion: :ref:`erosion layer managment <mustang_erosionlayer>`
  * calculation of the tendency to deposition :ref:`deposit fluxes <mustang_depositfluxes>`.

* exchanges from the water column point of view are processed in step3d_t via 
  "t3dmix_tridiagonal_settling.h" and compute also the effective deposit fluxes
* deposit step is processed after the call to step3d_t. This phase includes 

  * calculation of the deposit for each class, 
  * evolution of the sedimentary bed: 
    :ref:`deposition layer managment <mustang_depositlayer>`

* :ref:`morphodynamic <mustang_morphodynamic>` coupling.

The calculations are carried out cell by cell by considering most of the 
sedimentary variables at the center of the cell. The majority of the 
calculations are therefore carried out in 1DV.
Certain calculations must however be carried out taking into account the 
adjacent meshes:

* calculate skin stress has current are computed on the mesh edges
* calculate the slope of the bottom and the coefficients necessary to take into 
  account its effect on transport by bedload
* calculate the correction of horizontal sand fluxes 
* calculate the fluxes entering a cell induced by bedload and suspension 
  transport

**TODO**: add a scheme to explain the two main phases: erosion/deposit

.. _mustang_roughness:

Roughness length
****************

Mustang use **grain roughness length** to evaluate moving conditions of 
particles.

Mustang can also compute a **form roughness length** to account of ripple 
effect on flow and transmit it to the hydrodynamic code (here CROCO)

The **grain roughness length** could be :

* constant in time and uniform in space with **l_z0seduni** = .TRUE., in this 
  case, the skin roughness length is equal to z0seduni namelist value 
  (see :ref:`namelist namsedim_bottomstress <namsedim_bottomstress>`)
* variable in time and space with **l_z0seduni** = .FALSE., in this case, the 
  skin roughness length is computed at each time step from sediment bed 
  composition in each cell (i,j) :

  * if bathymetry is not defined in the cell: z0sed = z0sedmud  
    (see :ref:`z0sedmud in namsedim_bottomstress <namsedim_bottomstress>`)
    (to avoid division by zero in skinstress evaluation when neighbour cells 
    are used)
  * if bathymetry is defined in the cell: 
  
    * if sediment is not present, then z0sed = z0sedbedrock 
      (see :ref:`z0sedbedrock in namsedim_bottomstress <namsedim_bottomstress>`)
    * if sediment is present, 
      
      * if there is only mud in the superficial layer z0sed = z0seduni
      * if there is sand or gravel, Nikuradse formulation is used 
        (z0sed = diam/12)
        with diam corresponding to the ponderate sum of gravel and sand diameter

        :math:`diam = \sum_{n=igrav1}^{isand2} cv_{sed}(n,kmax)/c_{sedtot}(n,kmax) * diameter(n)` 
        

The **form roughness length** is computed and sent to CROCO
only if l_z0hydro_coupl (at each time step) or l_z0hydro_coupl_init 
(just at initialization) :

* if there is no sediment, z0hydro = z0_hydro_bed 
  (see :ref:`z0_hydro_bed in namsedim_bottomstress <namsedim_bottomstress>`)
* if there is sediment :
  
  * if there is more than 30% of mud in the first centimeter of sediment, 
    z0hydro = z0_hydro_mud 
    (see :ref:`z0_hydro_mud in namsedim_bottomstress <namsedim_bottomstress>`)
  * else the ponderate diameter of sand is used and 
    z0hydro = coef_z0_coupl * ponderate diameter of sand
    (see :ref:`coef_z0_coupl in namsedim_bottomstress <namsedim_bottomstress>`). 
    Note that gravel are not taking into account here




.. _mustang_shearstress:

Shear stress
************

The shear stress skin friction is computed following steps :

* compute current skin friction
* if cpp keys WAVE_OFFLINE is activated, compute wave skin friction  
* if cpp keys WAVE_OFFLINE is activated, compute combination between current 
  and wave skin friction

.. figure:: figures/mustang/shear_stress.png
    :width: 12cm
    :align: center

**Current skin friction**

Current skin friction is computed from the friction velocity using a 
logarithmic profile. The friction velocity :math:`u^*` is computed from 
roughness length z0 and current component (bottom (u,v) or barotropic 
(ubar,vbar) using a logarithmic profile :

:math:`u^* = \frac{\kappa \cdot \sqrt{u^2+v^2}} {ln(\frac{z} {z0})}` 
with :math:`z`, height of the bottom cell. 

or 

:math:`u^* = \frac{\kappa \cdot \sqrt{ubar^2+vbar^2}} {ln(\frac{z} {e \cdot z0})}` 
with :math:`z`, the water height. 

Current skin friction is compute using :
:math:`tauskin\_current = \rho_w \cdot (u^*)^2`


The following option are available :

* **l_tauskin_center**, if True, compute :math:`u^*` directly at (rho) location 
  (center of the cell) using immediate u,v components. This option use 4 points 
  of current components. If False, compute :math:`u^*` 
  components at (u,v) locations first and 
  then at the center of the cell. This option use 12 points of current 
  components.
* **l_tauskin_ubar** compute :math:`u^*` using ubar,vbar value instead of 
  bottom layer u,v values.
* **l_tauskin_upwind**: depending on current direction, use only component 
  upwind (not combinable with **l_tauskin_center** == True). 
  This option use 8 to 12 points of current components.
* **BBL**, activated by cpp key: computation is done via BBL module of CROCO 
  using constant roughness (from 160 microns diameter).
   **This option is not recommended** with MUSTANG due to constant roughness.

.. figure:: figures/mustang/tauskin.png    
    :width: 14cm
    :align: center


.. _mustang_waveskinfriction:

**Wave skin friction**

Wave skin friction is computed using Soulsby (1997) formula.

:math:`tauskin\_wave = \frac{1} {2} \cdot \rho_w \cdot f_w \cdot Uwave^2` 

With 

*   :math:`f_w` equal to **fricwav** 
    :ref:`namelist namsedim_bottomstress <namsedim_bottomstress>` 
    value or computed from :ref:`WAVE_OFFLINE file <mustang_wave_file>`
    variables (:math:`Uwave` and :math:`Pwave`) and roughness if **l_fricwave** 
    :ref:`namelist namsedim_bottomstress <namsedim_bottomstress>`  
    value is True using 
    :math:`f_w = 1.39 \cdot (\frac{Uwave \cdot Pwave} {2 \cdot \pi \cdot z0sed}) ^ {-0.52}`
*   :math:`Uwave` and :math:`Pwave` reading from :ref:`WAVE_OFFLINE file <mustang_wave_file>` 


**Combinaison of current and wave stresses**

Combinaison of current and wave stresses is done from :cite:t:`Soulsby1997` 
(Dynamics of marine sands - eq.69 and 70 page 92), :math:`tauskin` equal 
to :math:`tau\_max`

:math:`tau\_mean = tauskin\_current \cdot \left( 1 + 1.2 \cdot \left( \frac{tauskin\_wave} { tauskin\_current + tauskin\_wave} \right)^{3.2} \right)`

:math:`tau\_max = \sqrt{ \left( tau\_mean + tauskin\_wave \cdot |cos(phi)| \right)^2+ \left(tauskin\_wave \cdot |sin(phi)| \right)^2 }`

With :math:`phi` angle between current and wave.

.. note::

    abs() is used on cos() and sin() because of alternative direction of tau_w 
    in the vector 
    addition of tau_c and tau_w (see :cite:t:`Soulsby1997` 
    (Dynamics of marine sands - figure 16 page 89))


Settling
********

The settling process is taken into account during the advection-diffusion 
scheme in the water column and in the exchange from water to sediment via the 
deposit fluxes. 

.. _mustang_settlingvelocity:

**Settling velocity modelling strategy**

.. figure:: figures/mustang/settling.png
    :width: 15cm
    :align: center

The settling velocity is the main 
variable of the settling process and is moddelled differently for each substance 
type :

* GRAV: gravels are not transported in suspension, they have no settling 
  velocity because they are not in the water column

* SAND: sands have a constant settling velocity directly compute from :cite:t:`Soulsby1997`
  using their diameters defined in :ref:`SUBSTANCE namelist &nmlsands <nmlsands>` (diam_n). 
  
  :math:`Ws = 10^{-6} \cdot \frac{(107.33 + 1.049 \cdot Dstar^3 )^{0.5} -10.36}{D}`
  
  With :math:`Dstar = D \cdot 10^4 \cdot (g\cdot(\frac{\rho_s}{\rho_w}-1))^\frac{1}{3}`
  the dimensionless diameter of sediment and `D` diameter of sediment class,
  :math:`\rho_w` water density and :math:`\rho_s` sediment density.
  
  The resulting settling velocity could be high.

* MUD and Non Constitutive Particulate subtances: the settling velocity 
  can vary in time and space
  depending on the parameters chosen by user in 
  :ref:`SUBSTANCE namelist &nmlmuds <nmlmuds>`: ws_free_opt_n(), ws_free_min_n(), 
  ws_free_max_n(), ws_free_para_n(1:4,num substance), ws_hind_opt_n(), 
  ws_hind_para_n(1:2,num substance) ) or by cpp key for flocculation module 
  (see :ref:`Flocculation <mustang_flocculation>`)
  
  If flocculation module is not used, settling velocity is the result of the 
  choice on ws_free_opt_n and ws_hind_opt_n values in :ref:`SUBSTANCE namelist &nmlmuds <nmlmuds>`
  and is computed for every cell "i,j" and layer "k" in the water domain.
  
  :math:`Ws = max( ws\_free\_min\_n\ ;\ min( ws\_free\_max\_n\ ;\ Ws_{free} \cdot Hind))`

  See appropriate chapters for details on :ref:`free settling velocity <mustang_free_settling_velocity>` 
  and :ref:`hindered settling parameter <mustang_hindered_settling_parameter>`.

* Sorbed substances: the settling velocity of sorbed substance is the same as 
  the particulate susbtance to which it is associated

* Dissolved and fixed substances: no settling velocity

.. _mustang_free_settling_velocity:


**Free settling velocity**

:math:`Ws_{free}` the free settling velocity is computed from :

* if  ws_free_opt_n = 0: constant value, :math:`Ws_{free} = ws\_free\_min\_n`

* if  ws_free_opt_n = 1: formulation of :cite:t:`van_leussen_estuarine_1994`,  
  :math:`Ws_{free} = kC^m \cdot \frac{1 + aG}{1 + b G^2}`
    
  With :

  * :math:`k = ws\_free\_para\_n(1)` (= 0.0005 in the reference)
  * :math:`m = ws\_free\_para\_n(2)` (= 1.2 in the reference)
  * :math:`a = ws\_free\_para\_n(3)` (= 0.3 in the reference)
  * :math:`b = ws\_free\_para\_n(4)` (= 0.09 in the reference)
  * :math:`C` = Sum of concentration of MUD substances in the layer
  * :math:`G = \sqrt{ \frac{turbulence\ dissipation\ rate}{vertical\ viscosity\ coefficient}}` = turbulence energy

* if  ws_free_opt_n = 2: formulation of :cite:t:`winterwerp_1999`, 
  :math:`Ws_{free} = \frac{1}{18} \cdot \frac{( \rho_s - \rho_w)g}{\rho_w \nu} \cdot Dp^{3-nf} \cdot De^{nf-1}`

  With :

  * :math:`De = max( Dp + \frac{ka \cdot C}{kb \cdot \sqrt{G}}\ ;\ \sqrt{\frac{\nu}{G}})`
  * :math:`Dp = ws\_free\_para\_n(1)` =  Primary Particle Diameter, (= 4.10-6 in the reference)
  * :math:`ka = ws\_free\_para\_n(2)` = aggregation factor, (= 14.6 in the reference)
  * :math:`kb = ws\_free\_para\_n(3)` = breakup factor, (= 30000 in the reference)
  * :math:`nf = ws\_free\_para\_n(4)` = fractal dimension, (= 2 in the reference)
  * :math:`C` = Sum of concentration of MUD substances in the layer
  * :math:`G = \sqrt{ \frac{turbulence\ dissipation\ rate}{vertical\ viscosity\ coefficient}}` = turbulence energy
  * :math:`\nu = 0.00000102\ m^2/s` = water kinematic viscosity
  * :math:`g` = gravity
  * :math:`\rho_s` = sediment density
  * :math:`\rho_w` = water density

* if  ws_free_opt_n = 3: formulation of :cite:t:`wolanski_mixing_1989`,
  :math:`Ws_{free} = kC^m`
    
  With :

  * :math:`k = ws\_free\_para\_n(1)` (= 0.01 in the reference)
  * :math:`m = ws\_free\_para\_n(2)` (= 2.1 in the reference)
  * :math:`C` = Sum of concentration of MUD substances in the layer


.. _mustang_hindered_settling_parameter:

**Hindered settling parameter**

:math:`Hind` the hindered settling parameter is computed from :

* if  ws_hind_opt_n = 0:  no hindered effect, :math:`Hind = 1`

* if  ws_hind_opt_n = 1: formulation of Scott, 1984,
  :math:`Hind = (1- \phi)^m`

  With :

  * :math:`\phi = min(1\ ;\ \frac{C}{cgel})`
  * :math:`C` = Sum of concentration of MUD substances in the layer
  * :math:`cgel = ws\_hind\_para\_n(1)` (= 40 in the reference)
  * :math:`m = ws\_hind\_para\_n(2)` (= 4.5 in the reference)

* if  ws_hind_opt_n = 2: formulation of :cite:t:`winterwerp_flocculation_2002`,
  :math:`Hind = (1 - \phi_v)^m \cdot \frac{(1 - \phi)}{(1 + 2.5 \phi_v)}`

  With :

  * :math:`\phi = \frac{C}{\rho_s}`
  
  * If ws_free_opt_n is not 2 then :math:`\phi_v = \frac{C}{cgel}`
  * If ws_free_opt_n is 2 then :math:`\phi_v = \phi \cdot (\frac{De}{Dp})^{3-nf}`

    * :math:`De = max( Dp + \frac{ka \cdot C}{kb \cdot \sqrt{G}}\ ;\ \sqrt{\frac{\nu}{G}})`
    * :math:`Dp = ws\_free\_para\_n(1)` =  Primary Particle Diameter, 
      (= 4.10-6 in the reference)
    * :math:`nf = ws\_free\_para\_n(4)` = fractal dimension, (= 2 in the reference)

  * :math:`cgel = ws\_hind\_para\_n(1)` (= 40 in the reference)
  * :math:`m = ws\_hind\_para\_n(2)` (= 1 in the reference)
  * :math:`C` = Sum of concentration of MUD substances in the layer
  * :math:`\rho_s` = sediment density


* if  ws_hind_opt_n = 3: formulation of :cite:t:`wolanski_mixing_1989`,
  this formulation has to be combined with ws_free_opt_n = 3.
  
  If ws_free_opt_n is not 3 then no hindered effect :math:`Hind = 1`
    
  If ws_free_opt_n is 3 then :math:`Hind = \frac{1}{(C^2+b_w^2)^{m_w}}`

  With :

  * :math:`b_w = ws\_hind\_para\_n(1)` (= 2 in the reference)
  * :math:`m_w = ws\_hind\_para\_n(2)` (= 1.46 in the reference)
  * :math:`C` = Sum of concentration of MUD substances in the layer


.. _mustang_highsettlingvelocities:

**Treatment of high settling velocities: SAND variables**

For high settling velocities, the major part of the sediment are concentrated in a thin layer near 
bottom. The thickness of the bottom layer in water could be unadapted to represent correctly the 
concentration at bottom. This could lead to an underestimation of deposit fluxes and horizontal 
transport fluxes.

Furthermore, to avoid numerical instabilities, vertical transport is computed using sub time steps. 
The number of sub time steps depends on the settling velocity of each substance. 
For high settling velocities, this could be time consuming. 

In MUSTANG, these issues are considered for SAND variables only. 
It is considered that MUD have too low settling velocities and 
GRAVEL are not transported in suspension.

That is why three features have been developped for SAND variables in MUSTANG to treat these issues :

* vertical deposit fluxes are corrected considering a Rouse profile in the bottom layer in water. 
  The concentration is extrapolated at a given reference height (parameter **aref_sand** 
  of :ref:`MUSTANG namelist <mustang_nml>`) to obtain a correct deposit flow. 
* horizontal advection fluxes could, as an option, be corrected considering a Rouse profile of  
  concentration and the current logarithmic gradient near bottom. 
  This option is activated by a boolean l_corflux in :ref:`MUSTANG namelist <mustang_nml>`
* SAND sediments could, as an option, be considered as 2D variables, a boolean **l_sand2D**
  in :ref:`SUBSTANCE namelist &nmlsands <nmlsands>` specify for each SAND substance if
  it has to be treated as a 2D variable and not 3D. This option makes it possible 
  to treat the fall of SAND-type sediments by
  considering that the transport in suspension only takes place in the bottom layer
  (2D sand transport in a single layer). This makes it possible to skip the 
  vertical transport and mixing for this susbtance and save calculation time.
  As an option (**l_outsandrouse** in :ref:`SUBSTANCE namelist &nmlsands <nmlsands>`), 
  the Rouse profile is reconstructed in the outputs.
      

The Rouse profile used in those three features involves the ratio Ws/u* to calculate the 
Rouse number (Z in the formulation below). The formulations used are
those proposed by :cite:t:`vareilles_2013`

Rouse profile:

:math:`C(z) = C(a) \cdot (\frac{h-z}{z} \cdot  \frac{a}{z-a})^{Z}`

With: 

* :math:`a`: reference height
* :math:`h`: water height
* :math:`Z`: Rouse number


For :math:`\frac{W_s}{u_*}< 0.1`: :math:`\beta=1 , Z = \frac{W_s}{\kappa \cdot u_*}`

For :math:`0.1 <= \frac{W_s}{u_*}< 0.75`: :math:`\beta=1+2(\frac{W_s}{u_*})^2 , Z = \frac{W_s}{\beta \cdot\kappa \cdot u_*}`

For :math:`0.75 <= \frac{W_s}{u_*}< 1.34`: :math:`Z = 0.35 \frac{W_s}{u_*} + 0.727`

For :math:`1.34 <= \frac{W_s}{u_*}`: :math:`Z = 1.2`


.. figure:: figures/mustang/sand_suspension.png
    :width: 14cm
    :align: center



.. _mustang_flocculation:

Flocculation with FLOCMOD
*************************

Introduction
^^^^^^^^^^^^

Suspended particulate matter (SPM) dynamics in estuaries and coastal seas is 
driven by flocculation processes. These processes modify floc sizes and 
floc densities, and hence their settling velocity. This parameter is crucial 
when modelling SPM transport in coastal systems. It can be set as a constant 
value, or evaluated though an empirical function (such as Van Leussen 
relationship, see :ref:`settling velocity chapter <mustang_settlingvelocity>`) 
to mimic flocculation dynamics with processes “at equilibrium”.

**FLOCMOD** is a 0D size-class-based module developed by Ifremer to simulate 
the explicitly flocculation processes (See :cite:t:`verney_behaviour_2011`). 
It based on the population equation system originally proposed by 
:cite:t:`smoluchowski_versuch_1917`. As a size class-based model, this means 
that the floc size distribution is represented by a discrete number of sediment 
classes of increasing sizes. This module simulates the effect of turbulence and 
SPM concentration and flocculation processes, and uses the fractal approach to 
represent main floc properties (floc density, floc mass, floc settling 
velocity).

Future developments are scheduled to include seasonal variability in organic 
matter content and hence modulate flocculation processes, and floc resistance 
to breakup for instance.

Module description: FLOCMOD in CROCO
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**FLOCMOD** is available in CROCO using the SEDIMENT (USGS) module or the 
MUSTANG module. Using MUSTANG, **FLOCMOD** is activated with the CPP key 
**#key_mustang_flocmod**. The MUSTANG specific CPP keys must also be activated.

Floc size classes are defined as mud types in 
:ref:`SUBSTANCE namelist parasubstance_MUSTANG.txt <substance_nml>`. The floc 
diameter in the namelist correspond to the floc size of the given class. Update 
the number of sediment classes in param.h (ntrc_sub) accordingly. You may also 
update obc and input files and sediment initial distribution file if you want 
to prescribe a specific floc size distribution from rivers or open boundary 
conditions. Floc sizes are discrete classes, which means that floc created by 
aggregation or fragmentation is redistributed along the two nearest classes 
(in floc mass) using a mass-conservative interpolation scheme based on inverse 
distance.

.. figure:: figures/mustang/flocmod/Figure_01.png
    :width: 17cm
    :align: center

    Flocmod redistribution on discrete classes


FLOCMOD parameters are all defined in :ref:`MUSTANG namelist <mustang_nml>` 
within the flocmod namelist :ref:`namflocmod <namflocmod>`. The different 
parameters are listed and detailed below when describing flocculation processes.

To save computation time, probability kernels are mainly pre-processed before 
the computation loop, except the fragmentation by collision kernel. Be careful, 
if **l_COLLFRAG** is activated, computation time can be very significantly 
impacted.

FLOCMOD processes
^^^^^^^^^^^^^^^^^

Flocculation processes are actually competition between aggregation and breakup 
mechanisms, driven by turbulence, SPM concentration, and potentially salinity 
and organic matter content. The last two control parameter are not yet included 
in FLOCMOD explicitly. Aggregation is controlled by turbulent shear and 
differential settling, while fragmentation is exclusively controlled by shear, 
with different (concurrently usable) options: shear fragmentation, shear 
erosion, collision-induced fragmentation. All floc interactions are limited 
to “two-body” interactions. The generic equation given below define all 
processes involved in FLOCMOD, both in term of gain (G) or loss (L) per class. 
The main model variable is the number concentration of flocs Nk in a given 
class k. 
ASH, ADS and fragmentation by collision can be activated using boolean l_ASH, 
l_ADS and l_COLLFRAG respectively from the namelist.

.. figure:: figures/mustang/flocmod/flocmod.png
    :width: 17cm
    :align: center

    Flocmod processes


Floc fractal approach
^^^^^^^^^^^^^^^^^^^^^

Flocs observed in nature are characterized by a wide range of size and 
densities, based on mineral intrinsic features, the organic matter content in 
SPM, and based on hydrological and hydrodynamics factors. In general, small 
flocs have high excess densities (O(100-1000 kg/m3)), and large flocs low 
densities (O(10-100kg/m3)). In FLOCMOD, we use the fractal approach to 
represent floc characteristics :cite:p:`kranenburg_fractal_1994`: floc size D, 
floc mass M, floc excess density :math:`\Delta \rho` (:math:`\rho - \rho_w`). 
Flocs are formed from N primary particles with a unique size :math:`D_p` 
(f_dp0 in the namelist) and density :math:`\rho_p` (ros from the 
:ref:`SUBSTANCE namelist parasubstance_MUSTANG.txt <substance_nml>`). The floc 
structure (~compacity) is controlled by the fractal dimension 
:math:`n_f` (f_nf) such as: 

:math:`N = (\frac{D} {D_p})^n_f` 

:math:`M = \rho_p \cdot \frac{\pi} {6} \cdot {D_p}^3 \cdot N` 

:math:`\Delta \rho = (\rho_p - \rho_w) \cdot (\frac{D} {D_p})^{3-n_f}` 


.. figure:: figures/mustang/flocmod/Figure_02.png
    :width: 12cm
    :align: center

    Flocmod fractal approach


Shear rate G
^^^^^^^^^^^^

The shear rate G is an hydrodynamic parameter. If GLS_MIXING CPP key is used in 
CROCO, G can be directly calculated from :math:`\epsilon` such as: 

:math:`G = \sqrt{\frac{\epsilon}{\nu}}`

Otherwise, an :math:`\epsilon` vertical profile is calculated 
from Nezu and Nakagawa and the bottom friction velocity 
:math:`u^*` (from MUSTANG) such as: 

:math:`\epsilon = \frac{{u^*}^3}{\kappa h} \frac{h-z}{z}`

Where h is the water depth and z the distance from bottom.

Shear aggregation (:math:`G_{ASH}` ; :math:`L_{ASH}`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

These terms correspond to the gain or loss of class k particles when 
i) two particles in movement (by shear) collide and 
ii) the collision is efficient, i.e. the newly formed bound between the two 
particles can withstand the shear induced by the collision. The two-body 
collision probability function :math:`A_{SH}(i,j)` is a function of the shear 
rate :math:`G` and particle diameters :math:`D_i` and 
:math:`D_j` :cite:p:`mcanally_collisional_2000,mcanally_significance_2002`.

:math:`G_{ASH}(k) = \frac{1}{2} \sum_{M_i+M_j=M_k} \alpha_{ij} A_{SH}(i,j) n_i n_j`

:math:`L_{ASH}(k) = \sum_{i=1}^{nc} \alpha_{ik} A_{SH}(i,k) n_i n_k`

:math:`A_{SH}(i,j) = \frac{G}{6} (D_i + D_j)^3`

:math:`\alpha_{ij}` is the collision efficiency representing particle 
cohesiveness, i.e. the physico-chemical forces and the sticking properties 
of organic matter. In the actual version of FLOCMOD, 
:math:`\alpha_{ij} = \alpha` is a constant parameter (between 0 and 1) 
set in the FLOCMOD namelist. 

Differential settling aggregation (:math:`G_{ADS}` ; :math:`L_{ADS}`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

:math:`A_{DS}` represents collisions and 
aggregation that can occur when 2 flocs with 
different settling velocities can interact 
during settling. 
Kernels are similar to :math:`G_{ASH}` and :math:`L_{ASH}`, 
except that the collision probability :math:`A_{SH}` is 
substituted with :math:`A_{DS}` such as: 

:math:`A_{DS}(i,j) = \frac{\pi}{4} (D_i + D_j)^2 \mid W_{s,i} - W_{s,j} \mid`

Where :math:`W_{s,i}` is the floc settling velocity of class i, calculated 
from Stokes :

:math:`W_{s,i} = \frac{g}{18 \mu} \Delta\rho_i {D_i}^2`

Shear fragmentation (:math:`G_{SB}` ; :math:`L_{SB}`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Shear fragmentation represents the action of shear (turbulent) forces on flocs, 
leading to breakup.

:math:`G_{SB}(k) = \sum_{i=k+1}^{nc} FDSB_{ki} B_i n_i`

:math:`L_{SB}(k) = B_k n_k`

:math:`B_i = \beta_i G^{\beta_2} D_i (\frac{D_i - D_p}{D_p})^{\beta_3}`

:math:`\beta_i` is the fragmentation rate, 
indirectly related to yield strength and 
floc resistance to breakup. In the actual 
version of FLOCMOD, :math:`\beta_i` is a 
constant set in the FLOCMOD namelist. 
Following :cite:t:`winterwerp_flocculation_2002`, `\beta_2 = 3/2` and 
`\beta_3 = 3 - n_f`.

FDSB is the size distribution function of 
fragmented flocs by shear. Two modes are 
available: binary or ternary breakup.

* Binary distribution: fragmentation of a floc 
  with mass :math:`m_i` in two identical flocs 
  of mass :math:`m_i/2`.

  :math:`FDSB_{ij} = \left\{\begin{array}{ll}2 & \mbox{if } m_j = \frac{m_i}{2} \\0 & \mbox{otherwise}\end{array}\right.`

* Ternary distribution: fragmentation of a 
  floc with mass :math:`m_i` in one floc of 
  mass :math:`m_i/2` and 2 flocs of mass :math:`m_i/4`.

  :math:`FDSB_{ij} = \left\{\begin{array}{ll}1 & \mbox{if } m_j = \frac{m_i}{2} \\2 & \mbox{if } m_j = \frac{m_i}{4} \\0 & \mbox{otherwise}\end{array}\right.`


In FLOCMOD, binary fragmentation is activated if 
f_nb_frag = 2 and f_ater = 0, and ternary fragmentation
if f_nb_frag = 2 and f_ater = 0.5; Shear breakup can 
be only applied from a given floc size to limit 
fragmentation for small flocs. This can be set in 
FLOCMOD by changing f_dmin_frag.

Erosion fragmentation
^^^^^^^^^^^^^^^^^^^^^

Shear fragmentation by floc erosion is an additional 
option to represent floc breakup. In this case, flocs 
are not broken by 2 or 4 but a small fraction of the floc 
mass is eroded from the parent floc. This mode transfers 
a part of the shear fragmentation probability to floc 
erosion using f_ero_frac. This means that (1-f_ero_frac) 
contributes to binary/ternary fragmentation and f_ero_frac 
to fragmentation by erosion.

:math:`G_{SEB}` and :math:`L_{SEB}` are calculated 
identically to :math:`G_{SB}` and :math:`L_{SB}`, 
except that the fragmentation distribution changes 
according to the floc erosion parameter 
(FDSEB instead of FDSB): 

:math:`FDSEB_{ij} = \left\{\begin{array}{ll}1 & \mbox{if } m_j = m_i - f\_ero\_nbfrag \cdot m_i \\2 & \mbox{if } m_j = m_i \\0 & \mbox{otherwise}\end{array}\right.`

Collision fragmentation
^^^^^^^^^^^^^^^^^^^^^^^

Collision can not only contribute to form bigger flocs, 
but instead if turbulence is strong, collision can overpass 
floc strength and then contribute to break particles by 
mechanical failure. Hence, when activating this option, 
part of the collision probability (:math:`A_{SH}(i,j)`) 
can induce fragmentation. 

:math:`G_{CB}(k) = \sum_{i=1}^{nc} \sum_{j=i}^{nc} FDCB_{ij} \cdot A_{SH}(i,j) \cdot n_i \cdot n_j`

:math:`L_{CB}(k) = \sum_{i=1}^{nc} FDCB_{ik} \cdot A_{SH}(i,k) \cdot n_i \cdot n_k`

:math:`FDCB_{ij}` is the distribution of flocs after collision, and is 
function of the floc strength :math:`\tau_{y,i}` and the collision-induced 
shear stress between floc i and j: :math:`\tau_{collij,i}`. 

:math:`\tau_{collij,i} = \frac{8}{\pi} \frac{(G \frac{D_i + D_j}{2})^2}{F_p \cdot {D_i}^2 (D_i + D_j)} \frac{M_i \cdot M_j}{M_i+M_j}`

:math:`\tau_{y,i} = F_y \frac{\Delta\rho_i}{\rho_w}^\frac{2}{3-nf}` 


Fp and Fy can be user-defined in the FLOCMOD namelist 
as f_fp and f_fy respectively.

For two-body interactions (i and j), two types of failures 
are likely to happen and control the expression of 
:math:`FDBC_{ij}` :cite:p:`mcanally_aggregation_1999`:

*   Collision fragmentation #1 :
    :math:`\tau_{y,i} > \tau_{collij,i}` and :math:`\tau_{collij,i} > \tau_{y,j}`: 
    the collision-induced shear stress exceeds 
    the shear strength of the weakest 
    aggregate only, consequently during the 
    collision, the j floc breaks into two 
    fragments (:math:`F_{j,1}` and :math:`F_{j,2}`) such as 
    :math:`MF_{j,1} = (1-cfcst) \cdot Mj`  and 
    :math:`MF_{j,2} = cfcst \cdot Mj`. 
    :math:`F_{j,1}` is a free fragment while :math:`F_{j,2}` is 
    bound with the i floc. cfcst is the 
    inter-penetration depth, fixed as 3/16 
    based on :cite:t:`mcanally_aggregation_1999`. This parameter 
    is found in the namelist as f_cfcst.

*   Collision fragmentation #2: 
    :math:`\tau_{y,i} < \tau_{collij,i}` and :math:`\tau_{collij,i} > \tau_{y,j}`: 
    the shear stress is larger than shear 
    strength of both i and j flocs. Both flocs 
    break into two fragments (:math:`F_{i,1}`; :math:`F_{i,2}`) and 
    (:math:`F_{j,1}`; :math:`F_{j,2}`) such as :math:`[m_F{i,1}; m_F{j,1}]=(1-cfcst) [M_j; M_j]` 
    and :math:`[M_F{i,2} ;m_F{j,2}]=cfcst [M_j; M_j]`. Two particles are 
    formed from the two parent flocs :math:`F_{i,1}` 
    and :math:`F_{j,1}`. A third flocs is formed from 
    the two fragments (:math:`F_{i,2}` and :math:`F_{j,2}`) that 
    bound during collision.


The fraction of collision contributing to floc breakup 
is controlled through the parameter f_collfragparam. 

FLOCMOD execution
^^^^^^^^^^^^^^^^^

FLOCMOD can be non-conservative for high shear rates and/or high SPM 
concentration. To prevent for instabilities, FLOCMOD includes a sub-time 
step algorithm. After mass exchange due to flocculation, FLOCMOD checks 
if the new floc size distribution is fully positive or null. 
If true, execution continues. Otherwise, the time step 
is divided by two and a new floc size distribution is recalculated. 
This time-step adaptation is applied as long as floc size distribution 
contains negative mass. Flocculation is then repeated until reaching a 
cumulated time step corresponding to the CROCO time step.

It is possible to be slightly permissive and allow a small negative 
mass concentration (f_mneg_param). In this case, the class 
characterized by negative mass is set to 0 and the 
“corresponding added mass” is proportionally removed from the 
positive classes to be mass conservative. 
This can help to limit time step adaptation, and hence reduce 
computation costs.

It is also possible to disconnect FLOCMOD when SPM concentration 
is very low. In FLOCMOD, this concentration threshold (in g/l) 
is defined in f_clim and set by default to 0.001 g/l. 

Example
^^^^^^^

Test cases are provided see :ref:`FLOCMOD cases <TESTCASE_FLOCMOD>` 
for more informations.


Erosion process
***************

.. note :: 

        Patience, work in progress, meanwhile 
        see: https://mars3d.ifremer.fr/docs/doc_MUSTANG/doc.MUSTANG.erosion.html

.. _mustang_erosionfluxes:

**Erosion fluxes**

.. _mustang_lateralerosion:

**Lateral erosion**

The lateral erosion process modifies erosion fluxes as a function of current in
neighboring cells.

Additional erosion flows are calculated from the tangential component of the current and
several user-defined parameters in the corresponding namelist : 
:ref:`namsedim_lateral_erosion <namsedim_lateral_erosion>`

For "dry" cells, the additional erosion fluxes are put into the water of the neighboring wet cell.

For "wet" cells, if lateral erosion is enabled for wet areas (see parameter 
l_erolat_wet_cell in :ref:`namsedim_lateral_erosion <namsedim_lateral_erosion>`), the additional
erosion fluxes are put into the water of the same cell.


.. figure:: figures/mustang/lateral_erosion.png
    :width: 10cm
    :align: center

.. _mustang_erosionlayer:

**Erosion, layer managment**


Deposit process
***************

.. note :: 

        Patience, work in progress, meanwhile 
        see: https://mars3d.ifremer.fr/docs/doc_MUSTANG/doc.MUSTANG.deposit.html



Deposit processes are treated implicitly in water transport equations.
First, deposition flux trends are evaluated for each variable before advection 
computations.

Then after advection resolution, effective deposit is computed with new 
concentrations in water 
(estimated after transport and settling) and sediment layers are updated 
(see :ref:`Deposition layer managment <mustang_depositlayer>`)

.. _mustang_depositfluxes:

**Deposit fluxes**

**TODO: add formulation used for deposit fluxes**


.. _mustang_slipdeposit:

**Sliding fluxes**

A sliding process of the fluid mud is implemented. 
Only MUD sediments are concerned by this feature.
The modelling strategy consists in :

* compute the part of mud which slides if the slope is steep
* deposit this part towards lower neighboring cells 
  according to the slope

To activate this behavior, the boolean **l_slipdeposit** must be set to
.true. and the **slopefac** value in MUSTANG namelist
:ref:`&namsedim_deposition <namsedim_deposition>`  must be greater than 0.

The part of mud which slides on each cell limit is the product of
the slope by the deposit fluxe for each mud class in the cell and 
by the factor slopefac. 

No sediment slides if the slope is not positive.

The sum of sliding sediment over the four cell's limits could not be 
greater than the deposit flux computed in the cell.

.. figure:: figures/mustang/slip_deposit.png
    :width: 10cm
    :align: center


.. _mustang_depositlayer:

**Deposit layer managment**

.. note :: 

        Patience, work in progress

Consolidation
*************

The mixed-sediment consolidation model, detailed in :cite:p:`grasso_2015`,
is based on :cite:p:`toorman_1996` unifying theory for sedimentation and consolidation 
of several classes of sediment. 

Following Merckelbach’s derivation of Gibson equation, and using as state 
variable the mass concentration of each sediment class Ci, the mass 
conservation equation during consolidation can be written as:

:math:`\frac{\partial C_i}{\partial t}=+\frac{\partial}{\partial z} [\frac{k}{\rho_w}C_i \triangle (load)]`     (Equation 2)

with

:math:`\triangle (load)=C \frac{\rho_s - \rho_w}{\rho_s} + \frac{1}{g} \frac{\partial \sigma'}{\partial z}`     
       
where :

* C is the sediment total mass concentration, assuming the same grain density 
  :math:`\rho_s` for all sediment classes *i*, 
* *k* is the permeability (m/s), 
* :math:`\rho_w` is the water density, 
* *g* the gravity 
* :math:`\sigma'` the effective stress. 


In order to account for segregation due to polydispersity during sedimentation,
the sand settling velocity was chosen as the maximum between the sedimentation 
rate in Eq.2 and the hindered settling velocity :math:`Ws_{si}` hindered of 
the sand class *si* considered. 

The mud fraction, however, is only driven by the sedimentation rate in Eq. 2, 
so that finally the following equation 3 is solved:

:math:`\frac{\partial C_i}{\partial t}=+\frac{\partial}{\partial z} [C_i MAX(\frac{k}{\rho_w}C_i \triangle (load),Ws_{si,hindered}]`   (Equation 3)

We used a segregation formulation based on the relative mud 
concentration (:math:`C_{relmud}`):

:math:`C_{relmud}=\frac{C_{mud}}{1-\varphi_{sand}}=\varphi_{relmud} \rho_s`   (Equation 4)

with :

* :math:`C_{mud}` the mass concentration of mud (clay and silt) 
* :math:`\varphi_{sand}` the volumetric concentration of sand 
  (grain diameter > 63 µm), to express the hindered settling of sand 
  class *si* as:

  :math:`Ws_{si,hindered}=Ws_{si} [1-\frac{C_{relmud}}{C_{relmud_{crit}}}]^p`   (Equation 5)

  where :

  * :math:`Ws_{si}` is the non-hindered settling velocity estimated by 
    Souslby's (1997) formulation and the power *p* is defined as 4.65 according 
    to Richardson and Zaki's (1954) observations. 
  * :math:`C_{relmud_{crit}}` is an empirical parameter calibrated in order that 
    the sand settling becomes hindered by fine (muddy) particles when their 
    relative concentration get close to a threshold value.

The resolution of Eq.5 requires the specification of two constitutive 
relationships for the permeability and the effective stress, respectively 
(e.g. :cite:p:`alexis_1992`; :cite:p:`toorman_1999`).

The permeability constitutive relationship is computed in coupling 
two formulations.

The first is related to the void ratio e (e.g. :cite:p:`bartholomeeusen_2002`; 
:cite:p:`le_hir_dynamics_2011`), which reads:

:math:`k_e=k_1 e^{k_2}`   (Equation 6)

and the second is related to the relative volume fraction of fine particles 
relmud (see Eq.5), based on the fractal theory presented by 
:cite:p:`merckelbach_equations_2004` and :cite:p:`merckelbach_equations2_2004`, 
expressed as:

:math:`k_{\varphi}=K_k \cdot {\varphi_{relmud}}^{-n}`   (Equation 7)

with 

* :math:`n = \frac{2}{3-n_f}` 
* :math:`n_f` is the fractal number that characterizes the distribution of 
  solids in the sediment. 

Similarly, this fractal theory enabled to compute the effective stress as:

:math:`\sigma'=K_d \cdot {\varphi_{relmud}}^{n}`   (Equation 8)

where :math:`k_1, k_2, K_k, K_d, n` are empirical parameters.

.. note ::

   In the code, values from :cite:p:`grasso_2015` are: 

   * :math:`k_1` = 2e-9
   * :math:`k_2` = 3.7 

   And in :ref:`namsedim_consolidation <namsedim_consolidation>`, default 
   parameters from :cite:p:`grasso_2015` are :
   
   * :math:`K_k` corresponding to xperm1 = 4e-12
   * :math:`K_d` corresponding to xsigma1 = 6e+05
   * :math:`n` corresponding to xsigma2 = 6 (and corresponding to xperm2 = -6)



Diffusion within sediment and at interface
******************************************

Cpp keys involved: #key_noTSdiss_insed  #key_nofluxwat_IWS

.. warning :: 

        NOT TESTED YET IN CROCO
        Documentation to come after. 
        Meanwhile: https://mars3d.ifremer.fr/docs/doc_MUSTANG/doc.MUSTANG.diffu.html



Bioturbation
************

.. warning :: 

        NOT TESTED YET IN CROCO
        Documentation to come after. 
        Meanwhile: https://mars3d.ifremer.fr/docs/doc_MUSTANG/doc.MUSTANG.bioturb.html


.. _mustang_sed_dens:

Suspended sediment concentration effect on density
**************************************************

Witt cpp key SED_DENS, effects of suspended sediment on the density field are 
included with terms for the weight of each sediment class in the equation of 
state for seawater density as:

.. math::

   \rho = \rho_w+\sum_{i=1}^{nvpc}\frac{C_i}{\rho_{s,i}}\left(\rho_{s,i}-\rho_{w}\right)

This enables the model to simulate processes where sediment density influences 
hydrodynamics, such as density stratification and gravitationally driven flows.

.. note :: 

        Sand variable treated as 2D variable are 
        excluded of the sum and do not modify density



.. _mustang_morphodynamic:

Morphodynamic
*************

To activate morphodynamic means that the bathymetry used in the hydrodynamic 
model will evoluate with time. The following figure shows the difference 
between a non-morphodynamic (ie morphostatic) simulation and a morphodynamic 
simulation.

The user needs to activate cpp key #MORPHODYN and to set to true the boolean 
l_morphocoupl (see :ref:`&namsedim_morpho <namsedim_morpho>`) to run in 
morphodynamic mode.

.. figure:: figures/mustang/morpho.png
    :width: 12cm
    :align: center

The user can also accelerate morphologic evolution by using MF parameter 
(see :ref:`&namsedim_morpho <namsedim_morpho>`). In this case, two option are 
available to accelerate the changes :

* MF could amplified directly sediment height variation (l_MF_dhsed = T) on 
  water height. In this case, sediment height and the bed layers compositions 
  are not modified. Bedrock location is modified.
* MF could amplified erosion/deposition fluxes (l_MF_dhsed = F). In this case, 
  depending on sediment classes in the simulation, the bed layer composition 
  could be different from the case without MF or with (l_MF_dhsed = T) as 
  coarse sediment settled before small one. 
  Sediment height and bed layers compositions are modified but bedrock 
  location is maintained.


.. figure:: figures/mustang/morpho_MF.png
    :width: 15cm
    :align: center


Specific features
-----------------

.. _mustang_submassbalance_details:

Available online diagnosis: SUBMASSBALANCE 
******************************************

This functionnality allows you to compute for each substance :
            
* fluxes through boundaries
* budgets (stocks and fluxes ) in sub-domains

By default, one domain is considered, containing all the computational grid. 
User can also define one or several subdomain and boundaries in a specific file 
(see :ref:`submassbalance input file <mustang_submassbalance_inputfile>`).

To use this functionnality: set submassbalance_l=.true. in 
:ref:`SUBSTANCE namelist <substance_nml>`.

Two type of borders can be defined: closedsub-domains or open boundaries.


* For closed sub-domain (a budget sub-domain is only valid if the boundary 
  is closed ), this functionnality computes:

  * net cumulated fluxes through water (since the start date of massbalance 
    computation) in and out of a given sub-domain,
  * net cumulated input fluxes into the sub-domain due to rivers discharges,
  * total budget of substance in the sub-domain (total budget must be constant 
    if conservative substance),
  * stocks in the water column and in the sediment within the sub-domain 
    (if MUSTANG is activated),
  * net cumulated input fluxes into the sub-domain due to bedload transport 
    (if MUSTANG and bedload is activated).

* For open boundaries, this functionnality computes:

  * net cumulated fluxes through boundaries (since the start date of massbalance
    computation), sign depending on the definition of each segment of the 
    boundary.

Boundaries and sub-domains are defined for all water column (from the surface 
water to the bottom).


.. _mustang_submassbalance_outputfile:

Submassbalance results are writen in a separate netcdf file (path defined in 
:ref:`nmlsubmassbalance: parameter submassbalance_output_file <nmlsubmassbalance>`)

Each border can be retrieve by its name in border_name variable and each substance
can be retrieve by its name in tracer_name variable.
Units correspond to the unit of the substance, for example kg for sediment substance.

"border_*" variables correspond to opened borders results and mask.

"budget_*" variables correspond to closed domains results and mask.

Mask variables allow the user to check the border definition :

* border_mask_N and budget_mask_N: equals 1 if the mesh is a 
  South boundary ; -1 if the mesh is a North boundary and 0 otherwise
* border_mask_E and budget_mask_E: equals 1 if the mesh is a 
  West boundary ; -1 if the mesh is an East boundary and 0 otherwise
* budget_mask: equals 1 in the sub-domain and 0 out of the sub-domain

Header of an example submassbalance output file: ::

        dimensions:
            xi_rho = 821 ;
            eta_rho = 623 ;
            lchain = 200 ;
            time = UNLIMITED ; // (8748 currently)
            border = 89 ;
            budget = 3 ;
            tracer = 3 ;
        variables:
            double xi_rho(xi_rho) ;
                xi_rho:units = "index x axis" ;
            double eta_rho(eta_rho) ;
                eta_rho:units = "index y axis" ;
            double time(time) ;
                time:units = "seconds since 1900-01-01" ;
            double lon_rho(eta_rho, xi_rho) ;
                lon_rho:long_name = "longitude of RHO-points" ;
                lon_rho:units = "degree_east" ;
            double lat_rho(eta_rho, xi_rho) ;
                lat_rho:long_name = "latitude of RHO-points" ;
                lat_rho:units = "degree_north" ;
            double border(border) ;
            char border_name(border, lchain) ;
            int border_mask_N(eta_rho, xi_rho, border) ;
            int border_mask_E(eta_rho, xi_rho, border) ;
            double budget(budget) ;
            char budget_name(budget, lchain) ;
            int budget_mask_N(eta_rho, xi_rho, budget) ;
            int budget_mask_E(eta_rho, xi_rho, budget) ;
            int budget_mask(eta_rho, xi_rho, budget) ;
            double tracer(tracer) ;
            char tracer_name(tracer, lchain) ;
            double border_flux(time, tracer, border) ;
                border_flux:description = "FLux through line" ;
            double budget_total(time, tracer, budget) ;
                budget_total:description = "Global budget (should be constant if conservative var)" ;
            double budget_stwat(time, tracer, budget) ;
                budget_stwat:description = "Stock in water" ;
            double budget_stsed(time, tracer, budget) ;
                budget_stsed:description = "Stock in sediment" ;
            double budget_flux_ws(time, tracer, budget) ;
                budget_flux_ws:description = "FLux at interface water-sediment (> if from sed to wat)" ;
            double budget_flux_obc(time, tracer, budget) ;
                budget_flux_obc:description = "FLux from zone boundaries (>if in)" ;
            double budget_flux_source(time, tracer, budget) ;
                budget_flux_source:description = "FLux from rivers" ;



.. _mustang_dredging_details:

Dredging effect
***************

This feature has been developed to account for the impact of dredging in 
estuaries, channels, and harbors, where these anthropogenic activities 
cannot be overlooked.

During the simulation, sediment are removed from user defined areas in 
the domain and eventually discharged elsewhere in the domain.


To enable this feature, the user must complete the `dredging_location_file` 
and `dredging_settings_file` with at least one dredging zone.
(See :ref:`namelist for dredging <namdredging>` ,
:ref:`dredging setting file <dredging_setting_file>` and
:ref:`dredging netcdf location file <dredging_location_file>` )

An example of a namelist is given here :

.. code-block:: 

     &namdredging
        dredging_location_file = 'dredging_areas.nc'
        dredging_settings_file = 'dredging_settings.txt'
        dredging_out_file = 'dredging_out.nc'
        dredging_dumping_layer = 1
        dredging_dt = 3600.   
        dredging_dt_out = 3600.   /

The feature operates using designated dredging and dumping zones defined by 
`dredging_location_file` and `dredging_settings_file`. 
During the simulation, at user-defined time intervals (`dredging_dt`), 
MUSTANG assesses the depth of dredging areas. 
If the depth in certain cells is too shallow based on user defined criteria for 
that area, sediment is removed until the criteria is achieved. 
The extracted sediment is then either discharged in the designated dumping 
zone or excluded from the computation. MUDS and SANDS dredged sediments are 
released into the water column at a user-defined sigma level 
(`dredging_dumping_layer`), while GRAVELS are deposited directly. 
The sediments are evenly distributed across the dumping area.
The dredging and the dumping occur instantly.

A dredging zone is characterized by:

* a name
* a location provided in a netcdf file
* a dredging level in meter with a reference to the mean sea level 
  (and positive towards the bottom)
* a dumping zone where the dredged sediment is discharged. This is an option, 
  the dredged sediment could also just be remove from the model domain.

A dumping zone is characterized by:

* a name
* a location provided in a netcdf file

This dredging feature can be first explored with the ESTUARY test case, see
:ref:`ESTUARY test case <TESTCASE_ESTUARY>`


.. _dredging_setting_file:

Details of a dredging setting file
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The dredging setting file define the depth of the dredging in each area and 
the associated dumping area.

It is a text file with a first line of header not read by MUSTANG.
The file must contains one line by dredging area and the name must correspond 
to the name used in the 
:ref:`dredging netcdf location file <dredging_location_file>`.

In the example below, 3 zones are dredged. Zone_1 and zone_3 dredged sediments 
are dumped in a zone called dump_1. Zone_2 dredged sediments are dumped outside 
of the model area.

The level of dredging is given in m/mean sea level.


.. code-block:: 

    #Dredging_area depth(m/mean sea level) Dumping_area 
    zone_1     20.        dump_1
    zone_2     16.        none
    zone_3     25.        dump_1


.. tip::

    To dump outside of the model area, put `none` in the dumping area column


.. note::

    Criteria to dredge

    Sediment layers are dredged while h - (hsed - hsed_init) < dredg_depth
    
    With:
    
    * h: model bathymetry at initial state (m/mean sea level)
    * hsed: sediment height (m)
    * hsed_init: sediment_height at initial state (m). This is used to follow 
      bedrock level even in morphostatic simulation.
    * dredg_depth: depth defined in the `dredging_setting_file`

    If the dredg_depth aimed is in the middle of a sediment layer, the layer 
    is partially dredged.



.. _dredging_location_file:

Details of a dredging netcdf location file
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For each dredging or dumping name specified in the settings file, a 
corresponding variable of the same dimensions as the model must be present in 
the NetCDF file, containing:

* 0 = outside the area
* 1 = inside the area

The total surface of each dumping zone is computed by summing the surface 
areas of all cells within the zone. These total surfaces are then used to 
evenly distribute the dredged sediments.

An example of a netcdf file header is given below:

.. code-block:: 

        dimensions:
          eta_rho = 92 ;
          xi_rho = 202 ;
        variables:
          double zone_1(eta_rho, xi_rho) ;
          double zone_2(eta_rho, xi_rho) ;
          double zone_3(eta_rho, xi_rho) ;
          double dump_1(eta_rho, xi_rho) ;


.. note::

    Overlapping dredging areas

    In case of overlapping dredging areas, the dredging depths defined in 
    the dredging setting file are used to keep the deepest dredging zone
    in the corresponding cells.


Dredging output file
^^^^^^^^^^^^^^^^^^^^

For each dredging zone and each sediment class, MUSTANG compute the cummulative 
dredged mass over the simulation.

The output file specified in `dredging_out_file` namelist parameter is a netcdf 
file with a variable cummulative_mass of dimention the number of sediment 
class and the number of dredging areas.

An example of a netcdf file header is given below:

.. code-block:: 

        dimensions:
          lchain = 200 ;
          time = UNLIMITED ; // (188 currently)
          area = 3 ;
          class = 2 ;
        variables:
          double time(time) ; time:units = "seconds since 1900-01-01" ;
          double area(area) ;
          char area_name(area, lchain) ;
          double class(class) ;
          char class_name(class, lchain) ;
          double cummulative_mass(time, class, area)



FAQ and known issues 
--------------------

Coarse sediment in MUSTANG
**************************

In MUSTANG V1 (ie, when #key_MUSTANG_V2 is not defined), GRAVEL can not go in suspension, 
they will not move. Another way to deal with GRAVEL in V1 is to declare them as 
SAND. 
They will not travel far anyway in suspension, but at least they will impact the 
sediment dynamics. **If their diameter is greater than 2 mm, they will not impact 
the mean critical bed shear stress** (i.e. common critical bed shear stress for 
all sediment classes in V1).

Nevertheless, MUSTANG V2 is recommended to deal with coarse sediment.

Not yet implemented features 
****************************

Bioturbation, diffusion within sediment and at interface are code but have 
not been tested yet.


MUSTANG V1 vs MUSTANG V2
************************

Using the CPP key #key_MUSTANG_V2 is another way of dealing with erosion and 
deposition processes. A review of its implementation will be done in the next 
MUSTANG version to clarify it.

The main differencies are:

* porosity computation can be parametrize in V2 while in V1 it is constant
* erosion as a mixture whatever the cohesive fraction in V1 versus erosion by 
  class under conditions in V2 (which allow to add bedload in the process)
