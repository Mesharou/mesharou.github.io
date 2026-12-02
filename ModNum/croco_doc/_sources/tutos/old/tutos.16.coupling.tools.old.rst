Coupling tools
===============

A set of coupling tools is provided in ``croco_tools/Coupling_tools`` to help building and running coupled configurations: 
        
* First a few general scripts:  

=============== ==============================================================================
create_config   | Script to create your configuration directory tree and copy all the useful
                | scripts and files in the appropriate directories
run_env         | Source script to define a set of useful environment variables for your run.
                | It needs to be edited carefully when you start working on your configuration.
                | It is called at the begining of all other scripts!
run_cpl         Script to launch a coupled run
run_frc_croco   | Script to launch CROCO in forced mode
run_frc_wrf     | Script to launch WRF in forced mode
run_frc_ww3     | Script to launch WW3 in forced mode
=============== ==============================================================================

* ``croco_in``

================================ =============================================================
readme_preprocess                Readme to use croco_tools classic pre-processing (in matlab)
crocotools_param.m               Paths and parameter file for pre-processing
start.m                          Paths setup (for matlab)
make_ww3_grd_input_i..._grd.m    | Script to generate coord. and bathy. file for WW3 from 
                                 | croco_grd.nc file
cppdefs.h.frc                    Example of cppdefs.h for forced mode
cppdefs.h.frc.cfsr.online        Example of cppdefs.h for forced mode with online forcing
cppdefs.h.oa                     Example of cppdefs.h for OA coupled mode
cppdefs.h.ow                     Example of cppdefs.h for OW coupled mode 
cppdefs.h.owa                    | Example of cppdefs.h for OWA coupled mode
                                 | 
                                 | *Note: all these ``cppdefs.h.*`` will be linked to ``cppdefs.h``* 
                                 | *for compilation by ``make_CROCO_compil``*
make_CROCO_compil                Script to define some variables and launch CROCO jobcomp
croco.in.base                    | CROCO namelist file in which some stuff (timestep, etc)  
                                 | will be replaced by ``run_frc_croco`` or ``run_cpl`` scripts
================================ =============================================================

* ``ww3_in``

================================ =============================================================
make_WW3_compil                  Script to define some variables and launch WW3 compilation
script_make_CFSR_wind_for_ww3.sh Script to create wind input file for WW3 from CFSR
script_make_WRF_wind_for_ww3.sh  Script to create wind input file for WW3 from WRF
script_make_CROCO_current....sh  Script to create current and level input files for WW3
UV2T.sh                          Useful function to change from U,V to T grid   
**inputs_ww3**
----------------------------------------------------------------------------------------------
        switch_*_BENGUELA        Switches for the different modes
        ww3_grid.inp.base        | Grid input file in which some stuff (timesteps, etc)
                                 | will be replaced by ``run_frc_ww3`` or ``run_cpl`` scripts
        ww3_prnc.inp.*           prnc input file for prerpating ww3 input files      
        ww3_strt.inp             strt input file for running ``ww3_strt``
        ww3_shel.inp.base.*      | shel input files for the different modes in which some 
                                 | stuff (dates, etc) will be replaced by ``run_*`` script
        ww3_ounf.inp.base        ounf input file in which dates will be replaced
================================ =============================================================

* ``wrf_in``

================================ =============================================================
readme_download_CFSR_data        Some useful readme for WPS 
readme_wps                       Some useful readme for WPS
readme.Vtable                    Some useful readme for WPS
configure.namelist.wps_BENGUELA  Configure file to edit for running WPS and real
run_wps.bash                     Script to run wps (wrf pre-processing)
run_real.bash                    Script to run real (wrf pre-processing)
make_WRF_compil                  Script to compile wrf
**inputs_wrf**
----------------------------------------------------------------------------------------------
    configure.wrf.coupled        Example of configure file for compiling wrf in coupled mode
    configure.wrf.uncoupled      Example of configure file for compiling wrf in forced mode
    readme.Vtable                Some useful readme for WPS
    Vtable.CFSR_sfc_flxf06       Vtables for CFSR data
    Vtable.CFSR_press_pgbh06     Vtables for CFSR data
    namelist.input.base.complete Namelist base in which stuff will be replaced by ``run_real``
    namelist.input.prep.BEN...   Namelist example for a coupled AW run
    README.namelist              Readme to know all the namelist options available
    myoutfields.txt              | Example of file that can be prescribed in wrf namelist to
                                 | add/remove variable outputs
================================ =============================================================

* ``oasis_in``

================================ =============================================================
create_oasis_grids_for_wrf.sh    | Script to create grids.nc and masks.nc files for
                                 | OASIS for WRF(call the the oasis function not
                                 | implemented in WRF yet). Will be called in ``run_cpl``
create_oasis_restart_from_cal... Script to create restart files for OASIS from calm condition
create_oasis_restart_from_pre... | Script to create restart files for OASIS from  pre-existing 
                                 | model files. These scripts can be called in ``run_cpl``.
from_*.sh                        Useful functions called by the previous scripts        
to_wrf_stag_grid.sh              Useful functions called by the previous scripts 
create_oasis_toy_files.sh        | Script to create files that will be used by the toy model 
                                 | to mimic another model
**inputs_oasis**
----------------------------------------------------------------------------------------------
     make.ada_my                 Example file for OASIS compilation on ADA IDRIS cluster
     make.DATARMOR               Example file for OASIS compilation on DATARMOR cluster
     namcouple.base.*            | Namelist files for the different coupled modes in which
                                 | stuff will be replaced by ``run_cpl``
    namcouple.base.aw.debug      Example of a namelist file with debug options
    namcouple.base.aw.nointerp   Example of namlist with given interpolation file
    namcouple.base.*.toy*        | Namelist files for the different coupled modes in which
                                 | stuff will be replaced by ``run_cpl`` when using toy model
================================ =============================================================

* ``toy_in``: toy model sources and namelists. This toy model can be used to test coupling, it mimics a model by exchanging prescribed fields with oasis. For example if you are using CROCO and want to couple it with a wave model, you should first try to couple it with the toy wave model.


* ``script_run_cpl_inter``: Scripts for interannual runs in forced or coupled mode

================================ =============================================================
submitjob.sh                     Script to create and launch job 
header_*.sh                      | Job header for different machine.
                                 | Path toward model's executable, input directories,
                                 | namelist but also execution, output and restart directories
mynamelist.sh                    Namelist for the run ( models, dt, output,...)
myjobs.sh                        Informations about the job (date, job duration,...)
myenv_mypath.sh                  Environement for the machine and path to models
module.sh                        Load necessary module for the run 
lauch_*.sh                       Script to create app.conf for MPMD run
nam*.sh                          Update pre-filled namelist with namelist_exp.sh informations
get*.sh                          Get input file for the models
putfile_*.sh                     | Retrieve output and restart files and put them where it is
                                 | specified in header_*.sh
chained_job.sh                   | Submit all jobs at the beginning with the following having
                                 | condition on the previous
caldat.sh                        Return the calendar date and time given julian date
julday.sh                        | Calculate the Julian Day Number for a given month, day, 
                                 | and year.
caltools.sh                      Compute date for the experiment
================================ =============================================================


