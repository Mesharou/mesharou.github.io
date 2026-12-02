Running 
========

.. note:: For DATARMOR tutorial, first copy the inputs files of the 3 models

::

    cp -r $CROCO_DIR/DATA/BENGUELA_CPL/* $confs/BENGUELA/.

FORCED modes
^^^^^^^^^^^^

* To run CROCO in forced mode: 
  * edit ``run_frc_croco`` 
  * submit a job that launch (for DATARMOR, you can use job.DATARMOR.pbs, and edit it)
    
    ::

        ./run_frc_croco NB_PROCS # where NB_PROCS is the number of CPUs as in param.h

* To run WW3 in forced mode:
  * edit ``run_frc_ww3``
  * submit a job that launch (for DATARMOR, you can use job.DATARMOR.pbs, and edit it)
    
    ::

        ./run_frc_ww3 NB_PROCS # where NB_PROCS is the number of CPUs as in param.h


* To run WRF in forced mode: 

  * first you need to run ``real.exe`` WRF program which is a last pre-processing 
    step after WPS. A script is provided to help you run ``real.exe``: ``run_real.bash``. 
    You can find it in your ``$confs/BENGUELA/wrf_in`` directory. It also uses: 

    * ``configure.namelist.wps_BENGUELA``
    * ``namelist.input.base.complete``

      .. warning:: You need to use real.exe from uncoupled compilation even for a coupled run

    #. Edit user settings in ``run_real.bash``: paths, MPI settings...

       .. note:: For DATARMOR training first add the datarmor env loading
          ::

               source ~/croco_env.sh

    #. Eventually edit ``namelist.input.base.complete`` with you choice of parameterization. 
       *DO NOT EDIT* the stuff placed into brackets: ``<...>``, it will be replaced 
       by ``run_real.bash`` with appropriate values.

       .. warning:: For coupling with waves and currents, only YSU surface and boundary layer schemes are possible at the moment. Be sure to select these.

    #. Run ``run_real.bash`` (eventually using a batch job as ``job.wps.real.pbs``)
       ::

            ./run_real.bash configure.namelist.wps_BENGUELA NBPROCS >& run_real.log

       If real is successful, you will obtain in ``$confs/BENGUELA/wrf_files/YYYY``
       ::

            wrfinput_d01_DATE
            wrfbdy_d01_DATE
            wrflowinp_d01_DATE # if sst_update is set to 1
            wrfdda_d01_DATE # if nudging is activated i
            wrf*_d02_DATE # if you have 2 domains

       * Once ``real`` has been run, edit ``run_frc_wrf``

       * submit a job that launch (for DATARMOR, you can use job.DATARMOR.pbs, and edit it)
         ::

                ./run_frc_ww3 NB_PROCS # where NB_PROCS is the number of CPUs as in param.h


COUPLED modes
^^^^^^^^^^^^^^

* Go into  ``script_run_cpl_inter``

.. tabs::

   .. tab:: Coupling CROCO-TOY (wav or atm)

      * Eddit ``namelist_exp.sh``

        * Select the machine on which you want to submit the experiment (available for DATARMOR, IRENE, JEANZAY)::

            export MACHINE="DATARMOR"

        * Choose the configuration's name, the run extension and the models you want to use ::

            export CONFIG=BEGUELA
            export RUN=ow

            #
            export USE_ATM=0
            export USE_XIOS_ATM=0 
            #
            export USE_OCE=1
            export USE_XIOS_OCE=0
            #
            export USE_WW3=0
            #
            export USE_TOY=1

        * Fill the namelist/forcing part ::

            ### OASIS namelist ###

            export namcouplename=namcouple.base.${RUN}.toywav 

            ### CROCO ###
            export ini_ext='ini_SODA' # ini extension file (ini_SODA,...)
            export bry_ext='bry_SODA' # bry extension file (bry_SODA,...)
            export surfrc_flag="TRUE" # Flag if surface forcing is needed (FALSE if cpl)
            export interponline=0 # switch (1=on, 0=off) for online surface interpolation
            export frc_ext='blk_CFSR' # surface forcing extension(blk_CFSR, frc_CFSR,...). If interponline=1 just precise the type (ECMWF, CFSR,AROME,...)
            export tide_flag="FALSE" # the forcing extension must be blk_??? otherwise tide forcing overwrites it

            ### TOY ###
            export toyfile="/home2/datawork/mlecorre/COUPLING/CONFIG/BENGUELA/outputs_frc_ww3_CFSR/ww3.frc.200501.nc"
            export timerange='1,745'
            export toytype="wav" #oce,atm,wav
            [ ${toytype} == "oce" ] && model_to_toy="croco"
            [ ${toytype} == "atm" ] && model_to_toy="wrf"
            [ ${toytype} == "wav" ] && model_to_toy="ww3"
            export toynamelist="TOYNAMELIST.nam.${toytype}.${RUN}"

        * Precise the number of proc you want to use for each model ::

            ### PROC CROCO ###
            export NP_CRO=4
        
            ### PROC TOY ###
            export NP_TOY=2

        * The experiment is divided into jobs. Fill the period and the duration of both experiment (global) and job (individual)::

            #                                                           Period of Experiment
            export YEAR_BEGIN_EXP=2005
            export MONTH_BEGIN_EXP=1
            export DAY_BEGIN_EXP=1
            #                                                     Duration of the Experiment
            export EXP_DUR_MTH=$(( 3 * 1 ))
            export EXP_DUR_DAY=0
            #                                                                  Period of Job
            export YEAR_BEGIN_JOB=2005
            export MONTH_BEGIN_JOB=1
            export DAY_BEGIN_JOB=1
            #                                                            Duration of the Job
            export JOB_DUR_MTH=1
            export JOB_DUR_DAY=0

        * Configure your time step and grid size ::
         
            ### CROCO ###
            export TSP_OCE=1200
            export TSP_OCEF=60

            ### TOY ###
            export TSP_TOY=3600

            ### CPL ###
            export CPL_FREQ=21600

            #-------------------------------------------------------------------------------
            # Grids sizes
            #-------------------------------------------------------------------------------
            export wavnx=41 ; export wavny=42
            export ocenx=41 ; export oceny=42
            export hmin=75; # minimum water depth in CROCO, delimiting coastline in WW3

        * Output setting ::

            # CROCO
            export oce_nhis=18     # history output interval (in number of timesteps) 
            export oce_navg=18     # average output interval (in number of timesteps) 

        * If you want to use the CHAINED_JOB option select ::

            export CHAINED_JOB="TRUE"


   .. tab:: Coupling CROCO-TWOTOY (atm and wav)

      * Prepare your toy executables. In this example we present the case with an atmospheric (atm) toy model. To create the wav model please redo all these steps with the exention wav. 
          
          * Go inside toy_in folder

          * Eddit ``toy_model.F90`` 
             
              * Change executable name and model grid name used in oasis)::

                  CHARACTER(LEN=6) :: CMODEL_NAME = 'toyatm'

              * Choose the log file name ::

                  OPEN(UNIT=IOUTDIAG_UNIT,FILE='OUTPUT_TOY_atm.txt')

              * Change model grid name ( should be consistent with oasis namlist ::    

                  CALL OASIS_WRITE_GRID('toyat', NLON, NLAT, GLOBALGRID_LON, GLOBALGRID_LAT)
                  CALL OASIS_WRITE_CORNER('toyat', NLON, NLAT, 4, GLOBALGRID_CLO, GLOBALGRID_CLA)
                  CALL OASIS_WRITE_AREA('toyat', NLON, NLAT, GLOBALGRID_SRF)
                  CALL OASIS_WRITE_MASK('toyat', NLON, NLAT, INDICE_MASK(:,:))

          * Eddit the namelist name (with received/sent field) in ``read_namelist.F90`` ::

              OPEN(UNIT=10,FILE='TOYNAMELIST.nam.atm', ACTION='READ')

          * Compile the toy model by doing ::

              make > toy_make.out

          * Change the executable name ::
              
              cp toy_model toy_atm


   .. tab:: Coupling CROCO-WRF-WW3

      * Edit ``namelist_exp.sh``

          * Select the machine on which you want to submit the experiment (available for DATARMOR, IRENE, JEANZAY)
          
            ::

                export MACHINE="DATARMOR"

          * Choose the configuration's name, the run extension (owa in this case) and the models you want to use 
            
            ::

                export CONFIG=BEGUELA
                export RUN=owa

                #
                export USE_ATM=1
                export USE_XIOS_ATM=0 
                #
                export USE_OCE=1
                export USE_XIOS_OCE=0
                #
                export USE_WW3=1
                #

          * Fill the namelist/forcing part 
            
            ::
          
                ### OASIS namelist ###

                export namcouplename=namcouple.base.${RUN} 

                #### WRF namelist ###

                export wrfnamelist=namelist.input.prep.BENGUELA.${RUN}
                export NB_dom=1 # Number of coupled domains
                export wrfcpldom='d01'

                ### CROCO ###
                export ini_ext='ini_SODA' # ini extension file (ini_SODA,...)
                export bry_ext='bry_SODA' # bry extension file (bry_SODA,...)
                export surfrc_flag="FALSE" # Flag if surface forcing is needed (FALSE if cpl)
                export interponline=0 # switch (1=on, 0=off) for online surface interpolation
                export frc_ext='blk_CFSR' # surface forcing extension(blk_CFSR, frc_CFSR,...). If interponline=1 just precise the type (ECMWF, CFSR,AROME,...)
                export tide_flag="FALSE" # the forcing extension must be blk_??? otherwise tide forcing overwrites it 

                ### WW3 ###

                export flagout="TRUE" # Keep (TRUE) or not (FALSE) ww3 full output binary file (out_grd.ww3)
                export forcin=() # forcing file(s) list (leave empty if none)
                export forcww3=() # name of ww3_prnc.inp extension/input file

          * Precise the number of proc you want to use for each model 
          
            ::

                ### PROC CROCO ###
                export NP_CRO=4

                ### PROC WRF ###
                export NP_WRF=12

                ### PROC WW3 ###
                export NP_WW3=10

          * The experiment is divided into jobs. Fill the period and the duration of both experiment (global) and job (individual)
            
            ::

                #                                                           Period of Experiment
                export YEAR_BEGIN_EXP=2005
                export MONTH_BEGIN_EXP=1
                export DAY_BEGIN_EXP=1
                #                                                     Duration of the Experiment
                export EXP_DUR_MTH=$(( 3 * 1 ))
                export EXP_DUR_DAY=0
                #                                                                  Period of Job
                export YEAR_BEGIN_JOB=2005
                export MONTH_BEGIN_JOB=1
                export DAY_BEGIN_JOB=1
                #                                                            Duration of the Job
                export JOB_DUR_MTH=1
                export JOB_DUR_DAY=0

          * Configure your time step and grid size 
            
            ::
           
                ### WRF ###
                export TSP_ATM=100

                ### CROCO ###
                export TSP_OCE=1200
                export TSP_OCEF=60

                ### WW3 ###
                export TSP_WW3=3600     # TMAX = 3*TCFL
                export TSP_WW_PRO=1200  # TCFL --> ww3.grid to see the definition
                export TSP_WW_REF=1800  # TMAX / 2
                export TSP_WW_SRC=10

                ### CPL ###
                export CPL_FREQ=21600


                #-------------------------------------------------------------------------------
                # Grids sizes
                #-------------------------------------------------------------------------------
                export atmnx=56 ; export atmny=50
                export wavnx=41 ; export wavny=42
                export ocenx=41 ; export oceny=42
                export hmin=75; # minimum water depth in CROCO, delimiting coastline in WW3 

          * Output setting 
          
            ::
            
                # WRF
                export wrf_his_h=6                        # output interval (h)
                export wrf_his_frames=1000 # $((31*24))          # nb of outputs per file
                export wrf_diag_int_m=$((${wrf_his_h}*60))  # diag output interval (m)
                export wrf_diag_frames=1000 #$wrf_his_frames    # nb of diag outputs per file

                # CROCO

                export oce_nhis=18     # history output interval (in number of timesteps) 
                export oce_navg=18     # average output interval (in number of timesteps) 

                # WW3
                export wav_int=3600            # output interval (s)
                # ww3 file to be used for creating restart file for oasis 
                export ww3file=/home2/datawork/mlecorre/COUPLING/CONFIG/BENGUELA/outputs_frc_ww3_CFSR/ww3.200501.nc # Usually done by running a frc mode on the area

          * If you want to use the CHAINED_JOB option select 
            
            ::

                export CHAINED_JOB="TRUE"



* In the header (of the machine you selected in the namelist) complete the paths toward executables, inputs, namelists and job execution. When not used, leave empty (do not comment, it might create errors) ::

        #-------------------------------------------------------------------------------
        # where do we get the executables
        #-------------------------------------------------------------------------------
        export CROCO_EXE_DIR="/home2/datawork/mlecorre/COUPLING/CONFIG/BENGUELA_oce_toy/croco_in"
        export TOY_EXE_DIR="/home2/datawork/mlecorre/COUPLING/CONFIG/BENGUELA_oce_toy/toy_in"
        
        #-------------------------------------------------------------------------------
        #  where do we get the input files?
        #-------------------------------------------------------------------------------
        export INPUTDIRO="/home2/datawork/mlecorre/COUPLING/CONFIG/BENGUELA/croco_files_frc"
        export INPUTDIRC="/home2/datawork/mlecorre/COUPLING/CONFIG/BENGUELA_oce_toy/oasis_in"  #Where restart_from_calm condition.sh is located, help to define namelist too

        #-------------------------------------------------------------------------------
        #  where do we get the namelist files?
        #-------------------------------------------------------------------------------
        export OCE_NAMEDIR="/home2/datawork/mlecorre/COUPLING/CONFIG/BENGUELA_oce_toy/croco_in"
        export TOY_NAMEDIR="/home2/datawork/mlecorre/COUPLING/CONFIG/BENGUELA_oce_toy/toy_in"
        export CPL_NAMEDIR="/home2/datawork/mlecorre/COUPLING/CONFIG/BENGUELA_oce_toy/oasis_in/inputs_oasis"
        
        #-------------------------------------------------------------------------------
        #  where do we execute the job?
        #-------------------------------------------------------------------------------
        export EXEDIR_ROOT="/home2/datawork/mlecorre/COUPLING/CONFIG/BENGUELA_oce_toy/run_dir/execute"

        #-------------------------------------------------------------------------------
        #  where do we store the output files?
        #-------------------------------------------------------------------------------
        export OUTPUTDIR_ROOT="${EXEDIR_ROOT}/../outputs"
        export RESTDIR_ROOT="${EXEDIR_ROOT}/../restarts"

* Submit the experiment 
  ::

      ./submitjob.sh
      



