.. _tutos_convection:

Set up you own test case
=========================

Example: set up a convection test case: test case that 
mimic the winter convection happening in the North-Western 
Mediterranean sea. The example will be based on the REGIONAL 
test case with informations from the BASIN test case.


#. Create a configuration directory:

   ::

        mkdir ~/CONFIGS/CONVECTION

#. Copy the input files from croco sources:

   ::

        cd ~/CONFIGS/CONVECTION
        cp ~/croco/croco/TEST_CASES/REALIST_EXAMPLES/cppdefs_REGIONAL.h cppdefs.h
        cp ~/croco/croco/TEST_CASES/REALIST_EXAMPLES/param_REGIONAL.h param.h
        cp ~/croco/croco/TEST_CASES/REALIST_EXAMPLES/croco_REGIONAL.nml croco.nml
        cp ~/croco/croco/OCEAN/jobcomp .

#. Edit ``cppdefs.h``, ``param.h``, and ``croco.nml`` for your new CONVECTION case:

   * Add a dedicated key for this test case CONVECTION (in ``cppdefs.h``)
   * Set up a flat bottom; 2500 m deep (variable depth in ``ana_grid.F`` and follow what 
     is performed under the key BASIN, for instance)
   * Set up your grid: 1000x1000x200 grid points (respectively in xi, eta and vertical directions) 
     (parameters LLm0, MMm0, and N in ``param.h``)
   * Specify a length and width of 50km in both directions (xi, eta) (variables Length_XI, 
     Length_ETA in ``ana_grid.F``)
   * Set up an almost cold start with velocity component fields set to white noise 
     (see in ``ana_initial.F`` what is performed for other test cases and fill in arrays u,v) around 0.1 mm/s
   * Set up the initial ssh fields to zero (arrays zeta in ``ana_initial.F``)
   * Set up the initial stratification (i.e. the temperature and salinity fields)  
     (in ``ana_initial.F``: array t)
   * Set up the wind stress forcing (svstr, sustr in ``analytical.F`` ; you may follow what 
     is set for INNERSHELF; not necessary)
   * Set the permanent heat surface flux (stflx= -500 w/m2 (-500/rho0*Cp) in ``analytical.F``  
     in subroutine ``ana_stflux_tile``)

   .. warning:: 
      
      In `cppdefs.h`` do not forget to add the keys ANA_SSFLUX and ANA_BSFLUX .

   .. warning:: 
      
      In croco.nml, in case we add the salinity (with respect to the BASIN case), 
      do not forget to ask for salinity tracers in the history and averages files, 
      by adding the following lines in croco.nml:

      :: 

         &croco_salinity_history_fields
            out_his_aks = .true.
          /

         &croco_salinity_averages_fields
            out_avg_aks = .true.
            out_avg_swflx = .true.
          /

      Modify the value of Akt here:

      ::

         &croco_vertical_mixing
            Akv_bak = 1.e-4
            Akt_bak = 2*1.e-6
         /

   .. warning:: 
      
      In croco.nml we adjust the time step and ndtfast to reach the stability


#. Edit the compilation script ``jobcomp``:

   ::

        # set source, compilation and run directories
        #
        SOURCE=~/croco/croco/OCEAN
        SCRDIR=./Compile
        RUNDIR=`pwd`
        ROOT_DIR=$SOURCE/..

        #
        # compiler options
        #
        FC=$FC

        #
        # set MPI directories if needed
        #
        MPIF90=$MPIF90
        MPIDIR=$(dirname $(dirname $(which $MPIF90) ))
        MPILIB="-L$MPIDIR/lib -lmpi -limf -lm"
        MPIINC="-I$MPIDIR/include"

        # set NETCDF directories
        #
        #-----------------------------------------------------------
        # Use : 
        #-lnetcdf           : version netcdf-3.6.3                --
        #-lnetcdff -lnetcdf : version netcdf-4.1.2                --
        #-lnetcdff          : version netcdf-fortran-4.2-gfortran --
        #-----------------------------------------------------------
        #
        #NETCDFLIB="-L/usr/local/lib -lnetcdf"
        #NETCDFINC="-I/usr/local/include"
        NETCDFLIB=$(nf-config --flibs)
        NETCDFINC=-I$(nf-config --includedir)

#. Compile the model:

   ::

        ./jobcomp > jobcomp.log

   If compilation is successful, you should have a ``croco`` executable in your directory.


#. Run the model:

   * Classical launch command is (but should probably be launched in a 
     dedicated submission job in clusters... see next item):

     :: 

            mpirun -np NPROCS croco croco.nml

     where NPROCS is the number of CPUs you want to allocate. 
     ``mpirun -np NPROCS`` is a typical mpi command, but it may be 
     adjusted to your MPI compiler and machine settings.

   * **OR** by using a batch script (*e.g.* PBS) to launch the model 
     (in clusters), examples are provided:

     ::

            cp ~/croco/SCRIPTS/example_job_run_croco.pbs .

     Edit ``job_croco_mpi.pbs`` according to your MPI settings in ``param.h`` and launch the run:

     ::

            qsub example_job_run_croco.pbs


     .. warning:: 
      
         NPROCS needs to be consistent to what you indicated in ``param.h`` during compilation


#. If you want to try another mixing parameterization: 

   * Add in ``cppdefs.h``, in your CONVECTION case, the following cpp keys dedicated to the closure:

     ::

            #define GLS_MIXING

   * In croco.nml add this lines for GLS history and averages fields 

     ::

      &croco_gls_history_fields
         ! CPP: SOLVE3D && GLS_MIXING
         out_his_tke    = .true.   ! Turbulent kinetic energy
         out_his_gls    = .true.   ! GLS length-scale variable
         out_his_lscale = .true.   ! Turbulent length scale
      /

      &croco_gls_averages_fields
         ! CPP: AVERAGES && SOLVE3D && GLS_MIXING
         out_avg_tke    = .true.
         out_avg_gls    = .true.
         out_avg_lscale = .true.
      /

   * Recompile, and re-run the model

#. If you want to add stflux as tanh signal: 

   Copy the analytical.F file from the OCEAN directory to your config directory:
   ::

      cp ~/croco/croco/OCEAN/analytical.F .

   Replace the following lines in ``analytical.F``, ligne 870:
   ::

      #  ifdef TEMPERATURE
            if (itrc.eq.itemp) then
      !
      !  Set kinematic surface heat flux [degC m/s] at horizontal
      !  RHO-points.
      !
            do j=JstrR,JendR
               do i=IstrR,IendR
                  if (trim(testcase_name) == 'SC_WILLIS_DEARDORFF') then
                  stflx(i,j,itemp)= - 100./(rho0*Cp)
                  elseif (trim(testcase_name) == 'SC_DIURNAL_CYCLE') then
                  stflx(i,j,itemp)= srflx(i,j) - 75./(rho0*Cp)
                  else
                  stflx(i,j,itemp)=0.
                  endif
               enddo
            enddo
            endif
      !
      #  endif /* TEMPERATURE */

   with the following lines:

   ::

         real*4 r2,RR2
         !  Set kinematic surface heat flux [degC m/s] at horizontal
         !  RHO-points.
         !
            r2= 10**2
            ic = LLm0/2.
            jc = MMm0/2.
            do j=JstrR,JendR
               do i=IstrR,IendR
               RR2 =  (i+iminmpi-ic)*(i+iminmpi-ic)+(jminmpi-jc)*(jminmpi-jc)
               stflx(i,j,itemp)=(-200. -200. * tanh((r2-RR2)/1000.))/rho0/Cp
               enddo
            enddo

   * Recompile and re-run the model. 

