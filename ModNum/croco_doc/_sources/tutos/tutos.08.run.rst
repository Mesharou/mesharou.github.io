Running the model
=================

To run the model, you need to have completed pre-processing (for realistic cases) 
and compilation phases.
In your working directory you need to have:

* For an idealized simulation (*e.g.* test cases):

  * croco # model executable
  * croco.nml # namelist file (available for each test case croco source directory: TEST_CASES)

* For a realistic simulation:

  * croco # model executable
  * croco.nml # namelist file (example available in croco directory: croco_full.nml)

  * # in CROCO_FILES:
    
    * croco_grd.nc # grid file
    * croco_bdy.nc or croco_clm.nc # lateral boundary condition file
    * croco_frc.nc or croco_blk.nc # surface forcing file
    * croco_ini.nc # initial condition file

Edit croco.nml
^^^^^^^^^^^^^^^

You first need to set all time, I/O, and different parameters in the CROCO namelist 
file: ``croco.nml``.

If you want to run your own regional case, you will need to copy the CROCO namelist 
file ``TEST_CASES/croco_Regional.nml``, set by default for the BENGUELA_LR case, 
to your own ``croco.nml``. So you should have nothing to change. 

The detail of all ``croco.nml`` sections can be found here: 
:ref:`namelist croco.nml<namelist-croco.nml>` 

However you can check some settings:

* Time stepping:

  ::

    &croco_time_stepping
      ntimes = 384
      dt = 3600
      ndtfast = 60
      ninfo = 1
    /

  ``ntimes``: number of time steps
  ``dt[sec]``: baroclinic time step
  ``ndtfast``: number of barotropic time steps in one baroclinic time step)

  .. note:: 
    
    Your time steps should be set according to the stability constraints:

  * **Barotropic mode** 

    .. math::
        \frac{\Delta t}{\Delta x} \sqrt{ g H } \le 0.89

    Note that considering an Arakawa C-grid divides the theoretical stability limit by a 
    factor of 2.

    So for instance for a maximum depth of 5000 m and a resolution of 30 km:

    .. math::
        \Delta t \le \frac{0.89 \Delta x}{2 . \sqrt{g H} } 

        \Delta t \le 60 s

  * **3D advection**

    With 60 barotropic time steps in one baroclinic time step, this results in a baroclinic 
    time step of:

    .. math::
        \Delta t \le 3600 s

    You can check that this time step does not violate your CFL condition for your 
    advection scheme. 
    Typical CFL values for with Croco time-stepping algorithm are

    .. table:: 
        :align: center

        ================ ================
        Advection scheme Max Courant number 
        ================ ================
        C2                      1.587
        UP3                     0.871
        SPLINES                 0.916
        C4                      1.15
        UP5                     0.89
        C6                      1.00 
        ================ ================

    In the present BENGUELA_LR case, we use UP3:

    .. math::
        \frac{\Delta t}{\Delta x} . V_{max} \le 0.871

        V_{max} \le 0.871 \frac{30000}{3600}

        V_{max} \le 7.25 m/s 
  
    which is a very large allowed maximum horizontal velocity. 

* Vertical coordinate parameters:

  .. warning:: 
    
    These parameters should be set accordingly to pre-processing.

  ::

    &croco_s_coord
      theta_s = 7.0d0
      theta_b = 2.0d0
      Tcline = 200.0d0
    /

* By default no reference time is used, and time is referred to the beginning of the 
  simulation only using ``NTIMES``. If you want to define the start and stop of the 
  model by dates, you first need to edit *cppdefs.h*, define this key, and recompile 
  the model:

  ::

        #define USE_CALENDAR

  Then edit *croco.nml* input file:

  ::

    &croco_use_calendar
      start_date = "2000-01-01 00:00:00"
      end_date = "2000-02-01 00:00:00"
      dt_his = 1
      dt_avg = 6
      dt_rst = 12
    /

  In that case, ``dt_his``, ``dt_avg``, and ``dt_rst`` are the output frequency in hours for 
  history, averaged, and restart files respectively.

  .. warning:: 
    
    this replaces **ntimes** definition which is implicitly calculated.

  As we are running a climatological simulation, this is not very relevant (as the model 
  is cycled on a idealized 360-days period). This is more useful for interannual simulations. 


* Check the paths to your input files (they should be properly set by default):

  ::

    &croco_grid
      grdname = "CROCO_FILES/croco_grd.nc"
    /

    &croco_forcing
      frcname = "CROCO_FILES/croco_frc.nc"
    /

    &croco_bulk_forcing
      bulkname = "CROCO_FILES/croco_blk.nc"
    /

    &croco_climatology
      clmname = "CROCO_FILES/croco_clm.nc"
    /

    &croco_boundary
      bry_file = "CROCO_FILES/croco_bry.nc"
    /


* Indicate if you are starting from an initial or restart file and its path:

  ::

    &croco_initial
      nrrec = 1
      ininame = "CROCO_FILES/croco_ini.nc"
    /


  ``nrrec``: Switch to indicate start or re-start from a previous solution. ``nrrec`` 
  is the time index of the initial or restart NetCDF file assigned for initialization. 

  * If ``nrrec=1`` you are starting from an initial file. 
  * If ``nrrec=X with X a positive number``, you are starting from the Xth time record 
    in the restart file. 
  * If ``nrrec`` is negative (say ``nrrec=-1``), the model will start from the most 
    recent time record. That is, the initialization record is assigned internally.


* Indicate the frequency of restart files, and their paths:

  ::

    &croco_restart
      nrst = 384
      nrpfrst = -1
      rstname = "CROCO_FILES/croco_rst.nc"
    /


  ``nrst``: frequency of restarts in number of time steps

  ``nrpfrst=-1``: overwrite old restarts at each restart time, 

  ``nrpfrst=0``: store all restarts in one file, 

  ``nrpfrst=X with X a positive number``: store X restarts in one file

* Indicate if you want history (*e.g.* instantaneous) and/or averaged output files, 
  their output frequency, and path:

  ::

    &croco_history
      ldefhis = .true.
      nwrt = 72
      nrpfhis = 0
      hisname = "CROCO_FILES/croco_his.nc"
    /

    &croco_averages
    ntsavg = 1
    navg = 72
    nrpfavg = 0
    avgname = "CROCO_FILES/croco_avg.nc"
   /

  ``ldefhis``: T or F: do you want history files

  ``nwrt``: frequency of output in number of time steps

  ``nrpfhis`` is the way outputs will be stored:

  * ``nrpfhis=-1``: overwrite old history outputs at each output time, 
  * ``nrpfhis=0``: store all history outputs in one file, 
  * ``nrpfhis=X with X a positive number``: store X history outputs in one file

  ``ntsavg``: starting time step for the accumulation of output time-averaged data

  ``navg``: frequency of averaged outputs in number of time steps

  ``nrpfavg``: same as for history files

* Choose which variables to output (T or F flag):

  ::

    &croco_primary_history_fields
      out_his_zeta = .true.
      out_his_ubar = .true.
      out_his_vbar = .true.
    /

    &croco_primary_history_3d_fields
      out_his_u = .true.
      out_his_v = .true.
    /

    &croco_primary_history_tracer_fields
      out_his_tracer = 2*.true.
    /

    &croco_auxiliary_history_fields
      out_his_rho = .false.
      out_his_omega = .false.
      out_his_w = .true.
      out_his_akv = .false.
      out_his_bostr = .true.
      out_his_bustr = .false.
      out_his_bvstr = .false.
      out_his_wstr = .true.
      out_his_ustr = .true.
      out_his_vstr = .true.
      out_his_z_r = .false.
      out_his_z_w = .false.
    /

    &croco_temperature_history_fields
      out_his_akt = .true.
      out_his_shflx = .true.
      out_his_shflx_rsw = .true.
    /

    &croco_salinity_history_fields
      out_his_aks = .false.
      out_his_swflx = .true.
    /

    &croco_bulk_flux_history_fields
      out_his_shflx_rlw = .true.
      out_his_shflx_lat = .true.
      out_his_shflx_sen = .true.
    /

    &croco_hbl_history_fields
      out_his_hbl = .true.
    /

    &croco_lmd_bkpp_history_fields
      out_his_hbbl = .true.
    /

    &croco_vis_coef_history_fields
      out_his_visc3d = .false.
    /

    &croco_dif_coef_history_fields
      out_his_diff3d = .false.
    /

    &croco_gls_history_fields
      out_his_tke = .true.
      out_his_gls = .true.
      out_his_lscale = .true.
    /

  ::

    &croco_primary_average_fields
      out_avg_zeta = .true.
      out_avg_ubar = .true.
      out_avg_vbar = .true.
    /

    &croco_primary_3d_average_fields
      out_avg_u = .true.
      out_avg_v = .true.
    /

    &croco_primary_tracer_average_fields
      out_avg_tracer = 2*.true.
    /

    &croco_auxiliary_averages_fields
      out_avg_rho = .false.
      out_avg_omega = .true.
      out_avg_w = .true.
      out_avg_akv = .false.
      out_avg_bostr = .true.
      out_avg_bustr = .false.
      out_avg_bvstr = .false.
      out_avg_wstr = .true.
      out_avg_ustr = .true.
      out_avg_vstr = .true.
      out_avg_z_r = .false.
      out_avg_z_w = .false.
    /

    &croco_temperature_averages_fields
      out_avg_akt = .true.
      out_avg_shflx = .true.
      out_avg_shflx_rsw = .true.
    /

    &croco_salinity_averages_fields
      out_avg_aks = .false.
      out_avg_swflx = .true.
    /

    &croco_bulk_flux_averages_fields
      out_avg_shflx_rlw = .true.
      out_avg_shflx_lat = .true.
      out_avg_shflx_sen = .true.
    /

    &croco_bvf_averages_fields
      out_avg_bvf = .false.
    /

    &croco_hbl_averages_fields
      out_avg_hbl = .true.
    /

    &croco_lmd_bkpp_averages_fields
      out_avg_hbbl = .true.
    /

    &croco_vis_coef_averages_fields
      out_avg_visc3d = .false.
    /

    &croco_gls_averages_fields
      out_avg_tke = .true.
      out_avg_gls = .true.
      out_avg_lscale = .true.
    /


Other parameters in ``croco.nml`` file will be explored in the next tutorials.


Run the model
^^^^^^^^^^^^^^

* To run the BENGUELA_LR simulation in serial mode (1 CPU), just do:

  ::

        ./croco croco.nml

  Where croco is your executable compiled with all your chosen options and parameterizations 
  and croco.nml is your namelist file for croco.

* To run the BENGUELA_LR simulation in parallel (if you have compiled CROCO with ``#define MPI``):

  * By using classical launch command (on individual computers):

    :: 

        mpirun -np NPROCS croco croco.nml

  where NPROCS is the number of CPUs you want to allocate. ``mpirun -np NPROCS`` is a 
  typical mpi command, but it may be adjusted to your MPI compiler and machine settings.

  * **OR** by using a batch script (*e.g.* PBS) to launch the model (in clusters), 
    examples are provided:

    ::

        cp ~/croco/croco/SCRIPTS/example_job_croco_mpi.pbs .

    Edit ``example_job_croco_mpi.pbs`` according to your MPI settings in ``param.h`` 
    and to your machine MPI command, and launch the run:

    ::

        qsub example_job_croco_mpi.pbs


    .. warning:: 
      
        NPROCS needs to be consistent to what you indicated in ``param.h`` during compilation

* If your run is successful you should obtain the following files:

  ::

        croco_rst.nc # restart file
        croco_his.nc # instantaneous output file
        croco_avg.nc # averaged output file
        croco.log    #if you have defined the LOGFILE key in cppdefs.h : # define LOGFILE

``croco.log`` contains the standard output of your run (informations on your 
settings, input files, evolution of the time stepping). ``croco.log`` is also 
useful when your run blows up to search for the error.

You can explore your model outputs (croco_his.nc, croco_avg.nc) using different 
frameworks (ncview, ferret, etc). In the available tools interface are provided :

* In Matlab croco_tools, ``croco_gui``
* In Python croco_pytools, ``croco_pyvisu``

These are explored in other tutorials.

* Have a quick look at the results:

  ::

        ncview croco_his.nc

* Test: some questions:

  * What is the size of the grid (see param.h)?
  * What is the spatial resolution in both horizontal directions?
  * How many vertical levels do you have?
  * How are the vertical levels distributed (look for the cpp key ``NEW_SCOORD``)?
  * What are the initial dynamical conditions (see both cppdefs.h and croco.nml)?
  * What do the air-sea exchanges look like?

Tips in case of BLOW UP or ERROR
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* Check your time steps
* Eventually increase NDTFAST and/or decrease the baroclinic time step
* Check the location of your boundaries (in particular if your blow up point is located 
  close to them): it should not be placed on a too strong topographic gradient, 
  or coastline particular shape (it is usually better to have a boundary normally 
  crossing the coastline)
* Check the thickness and value of the sponge

