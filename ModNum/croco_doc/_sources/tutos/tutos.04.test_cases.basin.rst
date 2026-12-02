.. _tutos_basin:

BASIN
=====

#. Create a configuration directory:
   ::

        mkdir ~/CONFIGS/BASIN

#. Copy the input files for compilation from croco sources:
   ::

        cd ~/CONFIGS/BASIN
        cp ~/croco/croco/TEST_CASES/BASIN/cppdefs_BASIN.h cppdefs.h
        cp ~/croco/croco/TEST_CASES/BASIN/param_BASIN.h param.h
        cp ~/croco/croco/OCEAN/jobcomp .



You can check the BASIN settings in ``param.h`` and the cppkeys in ``cppdefs.h`` if you want. 

#. Compile your configuration with the ``jobcomp`` script: See :ref:`compilation-using-jobcomp` for details.


#. Compile the model:

   * By using classical launch command (on individual computers):

     ::

        ./jobcomp > jobcomp.log


   * **OR** by using a batch script (*e.g.* PBS) to launch the model (in clusters): For DATARMOR:

     ::

          cp $CROCO_DIR/job_comp_datarmor.pbs .
          qsub job_comp_datarmor.pbs

   If compilation is successful, you should have a ``croco`` executable in your directory. 

   You will also find a ``Compile`` directory containing the model source files:

   * ``.F`` files: original model source files that have been copied from ``$croco/OCEAN``
   * ``_.f`` files: pre-compiled files in which only parts defined by cpp-keys are kept
   * ``.o`` object files

#. Copy the namelist input file for the ``BASIN`` case: 
   :: 

      cp ~/croco/croco/TEST_CASES/croco_Basin.nml croco.nml

   Eventually edit it.



#. Run the model:
   ::

      ./croco croco.nml > croco.out

   If your run is successful you should obtain the following files:

   ::

      basin_rst.nc # restart file
      basin_his.nc # instantaneous output file

#. You can have a look at the results with ``ncview``:
   :: 

      ncview basin_his.nc

#. Test: some questions:

   * What is the size of the grid (see ``param.h``)?
   * What are the names of the horizontal directions?
   * What is the spatial resolution in both horizontal directions?
   * How many vertical levels do you have?
   * How are the vertical levels distributed (look for the cpp key ``NEW_S_COORD``)?
   * What are the initial dynamical conditions (see both ``cppdefs.h`` and ``croco.nml``)?
   * What do the air-sea exchanges look like?


#. Re-run this case in parallel on 4 CPUs:

   To run in parallel, your first need to edit ``cppdefs.h``, ``param.h``, and to recompile.

   * Edit ``cppdefs.h``:

   ::

        # define MPI 

   * Edit ``param.h``:

   ::

      !----------------------------------------------------------------------
      ! MPI related variables
      !----------------------------------------------------------------------
      ! Domain subdivision parameters
      ! NPP            Maximum allowed number of parallel threads;
      ! NSUB_X,NSUB_E  Number of SHARED memory subdomains in XI/ETA directions;
      ! NNODES         Total number of MPI processes (nodes);
      ! NP_XI,NP_ETA   Number of MPI subdomains in XI/ETA directions;
      #ifdef MPI
            integer, parameter :: NP_XI = 1
            integer, parameter :: NP_ETA = 2
            integer, parameter :: NNODES = NP_XI*NP_ETA
            integer, parameter :: NPP = 1
            integer, parameter :: NSUB_X = 1
            integer, parameter :: NSUB_E = 1
      ....
      #endif

   .. note:: MPI tiles should be at least 20x20 points. 

   * Recompile.


   * Run the model in parallel:

     * By using a classical launch command (on individual computers):

       :: 

            mpirun -np [NPROCS] croco croco.nml

       where ``[NPROCS]`` is the number of CPUs you want to allocate. 
       ``mpirun -np [NPROCS]`` is a typical mpi command, but it may 
       be adjusted to your MPI compiler and machine settings. For the example above (with NNODES=2), you can use ``mpirun -np 2 croco croco.nml`` to run on 2 CPUs.

     * **OR** by using a batch script (*e.g.* PBS) to launch the 
       model (in clusters), examples are provided:

       ::

            cp ~/croco/croco_tools/job_croco_mpi.pbs .

     Edit ``job_croco_mpi.pbs`` according to your MPI settings in ``param.h`` and launch the run:

     ::

            qsub job_croco_mpi.pbs



   .. warning:: [NPROCS] needs to be consistent to what you indicated in ``param.h`` during compilation



