Preparing your environment and work architecture 
=================================================

.. note:: In the following:
  ``$croco`` refers to CROCO source directory
  ``$tools`` refers to CROCO_TOOLS source directory
  ``$confs`` refers to a directory where you will create and run your different configurations

First copy the ``create_config`` file::

        cp $tools/Coupling_tools/create_config $confs/.
        cd $confs

.. note:: To use the Coupling tools, you need to work in a bash environment, if your default shell is not bash (like on DATARMOR), just type::

        bash

  If you are working on DATARMOR, also load the environment bash file::

    source ~/croco_env.sh

Then edit ``create_config``, and choose only croco and toy models::

    # Home and Work configuration directories
    # ---------------------------------------
    export hconf=$confs/BENGUELA
    export wconf=$confs/BENGUELA

    # CROCO parent directory 
    # (where croco_tools directory and croco source directory can be found)
    # -----------------
    export croco=$croco/..
    
    # Options for you configuration
    # -----------------------------
    use_croco=1
    use_oasis=1
    use_wrf=1
    use_ww3=1
    use_toy=1

And run it::

    ./create_config

Your configuration directory is now set-up, you can explore it, you will find:

=============== ========================================================================================
readme_cpl      summary of the coupling tools contents and explanations to run a coupled model
run_env         environment file for running a coupled configuration
run_frc_*       scripts to run a forced simulation
run_cpl         script to run a coupled simulation
job.*           examples of job script in some machines 
croco_in        croco inputs directory: where you will compile and edit input files
wrf_in          wrf inputs directory: where you can run WRF pre-processing, and prepare input files
ww3_in          | ww3 inputs directory: where you can find a few scripts for pre-processing and 
                | prepare input files (NB: a script to compile is also provided)
oasis_in        scripts for preparing oasis restart files, and namcouple base files
toy_in          toy model and namelist input files
croco_files     where your croco input files should be placed (croco_ini.nc, croco_bdy.nc, ...)
wrf_files       where your wrf input files should be placed (wrfinput_d01, ...)
ww3_files       where your ww3 input files should be placed (bottom, mask, ...)
oasis_files     where your oasis input files should/will be placed (grids.nc, ...)
toy_files       where your toy input files should be placed
=============== ========================================================================================

Go to your configuration directory and edit ``run_env``. 

.. note:: On DATARMOR tutorial, you do not need to add modules as they are already loaded through ``croco_env.sh``, as well as ``NETCDF``, so you just need to comment the ``NETCDF`` line and edit the ``CPL_HOME`` and ``CPL_WORKDIR``, which be all located in your workdir for simplicity here, and set the paths to your model directories

::

        # add your environment file:
    source ~/croco_env.sh

    export NETCDF=$(nf-config --prefix)

    # HOME directory of your machine
    # (where you will store scripts and model sources)
    # --------------------------
    CPL_HOME=$work/TRAINING_2019

    # WORK/SCRATCH general directory of your machine
    # (where you will run the models)
    # --------------------------
    CPL_WORKDIR=$work/TRAINING_2019
 
        # Model sources directory
        # --------------------------
        echo 'define Model sources directories'
        export wrf=$CPL_HOME/wrf/WRFV3.7.1
        export croco=$CPL_HOME/croco
        export ww3=$CPL_HOME/ww3/model
        export oasisdir=$CPL_HOME/oasis/OASIS3-MCT_3.0_branch/compile_oasis3-mct

And source it::

    source run_env

Your configuration is now set-up. 

