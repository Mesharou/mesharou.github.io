Compiling in coupled mode
-------------------------

.. warning::  You need to compile OASIS **before** compiling the models

.. note:: In case of error during compilation, refer to the "Tips in case or error during compilation" below

Compiling OASIS
^^^^^^^^^^^^^^^

#. You need to have dowloaded the OASIS sources (see Download section)
   They are assumed, in the following, to be under: ``~/oasis/OASIS3-MCT_3.0_branch/oasis3-mct``

#. Then, explore the ``oasis3-mct`` directory, you will find:

   * ``doc``: oasis documentation
   * ``lib``: ``mct``, ``psmile``, and ``scrip`` libraries folders
   * ``util``: with notably ``make_dir`` folder containing ``TopMakefileOasis3``, ``make.inc``, and several ``make.*`` for different machines
   * ``examples``

#. Enter the ``make_dir`` directory
   ::

       cd ~/oasis/OASIS3-MCT_3.0_branch/oasis3-mct/util/make_dir

#. Edit the configure file for your machine ``make.*``. 

#. Edit the ``make.inc`` file to point to your ``make.yourmachine`` (example: ``make.datarmor`` for DATARMOR cluster)
   ::

        include  $(home)/oasis/OASIS3-MCT_3.0_branch/oasis3-mct/util/make_dir/make.datarmor

   .. warning:: Absolute paths are mandatory in ``make.*`` files!

#. Clean your directory and launch compilation
   ::

       make realclean -f TopMakefileOasis3 > oasis_clean.out
       make -f TopMakefileOasis3 > oasis_make.out

   If compilation is successful, you should find in ``~/oasis/OASIS3-MCT_3.0_branch/`` a ``compile_oasis3-mct`` directory including:

   * ``lib`` containing ``libmct.a  libmpeu.a  libpsmile.MPI1.a  libscrip.a`` 
   * ``build``

   .. note:: 
    In case of error during compilation, note that classical errors are associated to: 

   * files missing executable permission 
   * issues in the paths given in ``make.yourmachine`` 
   * compilation options that have to be set carefully (in ``make.yourmachine``) 

Compiling CROCO
^^^^^^^^^^^^^^^

#. Go to ``croco_in`` to compile CROCO:

   ::

       cd $confs/BENGUELA/croco_in

   A script is provided to help you: ``make_CROCO_compil`` as well as ``cppdefs.h.*`` files for the different cases. You can edit ``make_CROCO_compil`` or follow the instructions below to compile:

   To work in coupled mode you need to activate the following cppkeys in ``cppdefs.h``:

   ::

       #define OA_COUPLING
       #define MPI

   .. warning:: ``MPI`` is mandatory for coupling, even if the run is launched on 1 CPU. Indeed the MPI communicator is used to communicate with OASIS. 

#. Edit all the paths in ``jobcomp`` and notably OASIS path ``PRISM_ROOT_DIR``:
   
   .. note::

         For running this tutorial on DATARMOR, first, you need  to add a line to source the environment file:
         
         ::

            # add environment file
            #
            source ~/croco_env.sh

   Then, edit the other paths:
   ::

        # set source, compilation and run directories
        #
        SOURCE=$croco/OCEAN
        SCRDIR=./Compile
        RUNDIR=`pwd`
        ROOT_DIR=$SOURCE/.. 
        #
        # determine operating system
        #
        OS=`uname`
        echo "OPERATING SYSTEM IS: $OS"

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

        # set OASIS-MCT (or OASIS3) directories if needed
        #
        PRISM_ROOT_DIR=$OASISDIR

#. And compile:
   ::

      ./jobcomp >& compile_coupled.log

   If compilation aborts (netcdf errors in oasis functions), you may need to change the following lines to:

   ::

      LDFLAGS1="$LDFLAGS1 $LIBPSMILE $NETCDFLIB"
      CPPFLAGS1="$CPPFLAGS1 ${PSMILE_INCDIR} $NETCDFINC"
      FFLAGS1="$FFLAGS1 ${PSMILE_INCDIR} $NETCDFINC"

   Then try to compile again. 

Compiling WRF
^^^^^^^^^^^^^

.. note:: 
   
      We are using WRF3.7.1 version in this tutorial + some modified routines for coupling (with waves notably). 
      These modified routines are not part of the WRF distributed version yet, but will soon be included.
      Meanwhile, we provide these modified routines along with the compatible WRF3.7.1 version. 
      *One can adapt these modified routines to a more recent version of WRF if needed.* 

.. note:: WRF needs to be compiled both in forced and coupled modes. 

For DATARMOR training, WRF has been compiled, and you can just copy the source and compiled files

::

      mkdir -p $work/TRAINING_2019/wrf
      cp -r $CROCO_DIR/SOURCE_CODES/WRF/WRFV3.7.1_compiled $work/TRAINING_2019/wrf/WRFV3.7.1

Otherwise, if you want to compile by yourself, here are the instructions:

.. note:: In ``$confs/BENGUELA/wrf_in`` a script is provided to help you compile WRF: ``make_WRF_compil`` as well as ``configure.wrf.*`` examples for the different cases. You can edit it and run it, or follow the instructions below.

#. First copy the WRFV3.7.1 sources, **and the modified routines for coupling**
   ::

         mkdir $work/TRAINING_2019/wrf
         cp -r $CROCO_DIR/SOURCE_CODES/WRF/WRFV3.7.1 $work/TRAINING_2019/wrf/.
         rsync -av $CROCO_DIR/SOURCE_CODES/WRF/modified_routines/* $work/TRAINING_2019/wrf/WRFV3.7.1/.

#. Enter WRF directory, and configure your compilation
   ::

         cd $work/TRAINING_2019/wrf/WRFV3.7.1 
         # cleaning before configure (must be done if you re-compile)
         ./clean -a
         # Then launch configure
         ./configure

   Choose distributed memory option (dm) and compiler option in adequation with your machine setup (in our case it will be #24). 

   .. note:: 

      * For creating model output files larger than 2Go, you should consider using netcdf large file support function. It is activated through the ``WRFIO_NCD_LARGE_FILE_SUPPORT`` environment variable (set to 1). This is done in the present tutorial in croco_env.csh. 

      * WRF is strict on netcdf dependencies, meaning that problems during compilation are often due to netcdf settings. WRF uses:
   
         * ``NETCDF`` environment variable that can be set before launching configure, otherwise configure will ask you to provide your netcdf full path
         * ``NETCDF4`` environment variable that can be set to 1 if you want to use netcdf 4 facilities (if your netcdf library allows it). When using netcdf4 library, check if all dependencies are properly set, they are usually found with ``nf- config --flibs`` command
         * always check all the lines associated to netcdf library and dependencies in the generated ``configure.wrf``: ``NETCDF4_IO_OPTS``, ``NETCDF4_DEP_LIB``, ``INCLUDE_MODULES`` (last line should be netcdf inlcude path), ``LIB_EXTERNAL`` (last line should be netcdf library and its dependencies).

#. Check and edit the generated ``configure.wrf`` file. Notably edit the parallel compiler lines
   ::

         DM_FC           =       mpiifort
         DM_CC           =       mpiicc

#. First compile in uncoupled mode
   ::

        ./compile em_real >& compile_uncoupled.log


   .. note:: WRF supports using multiple processors for compilation. The default number of processors used is 2. But you can compile with more processors by using the ``J`` environment variable set (example for 8 processors: ``J=-j 8``).

   .. note:: 
      
         WRF compilation will take a while (about 1h) and may take a lot of memory. You may need to launch compilation in a job. For DATARMOR training, a job is provided:
         ::

            cp $CROCO_DIR/job_compile_wrf.pbs .

   If compilation is successful, you will find in ``main`` the following executables:

    ``wrf.exe``
    ``real.exe``
    ``ndown.exe``
    ``tc.exe``

#. Copy them to dedicated directory (as well as your configure.wrf, in case you need to recompile)
   ::

         cd $work/TRAINING_2019/wrf/WRFV3.7.1
         mkdir exe_uncoupled
         cp configure.wrf exe_uncoupled/.
         cp main/*.exe exe_uncoupled/.
         cp compile_uncoupled.log exe_uncoupled/.

#. To compile in coupled mode, you need to edit ``configure.wrf``, first copy it to ``configure.wrf.coupled``
   ::

         cp configure.wrf configure.wrf.coupled

   And then edit ``configure.wrf.coupled``
   ::

         # Just before: #### Architecture specific settings ####, add for OASIS:
         OA3MCT_ROOT_DIR = $(OASISDIR)

         # In: #### Architecture specific settings ####, add -Dkey_cpp_oasis3 :
         ARCH_LOCAL      =       -DNONSTANDARD_SYSTEM_FUNC -DWRF_USE_CLM $(NETCDF4_IO_OPTS) -Dkey_cpp_oasis3

         # In: # POSTAMBLE, add includes and libraries associated to OASIS before netcdf ones, as follows:
         INCLUDE_MODULES =   $(MODULE_SRCH_FLAG) \ 
               $(ESMF_MOD_INC) $(ESMF_LIB_FLAGS) \
               -I$(WRF_SRC_ROOT_DIR)/main \ 
               -I$(WRF_SRC_ROOT_DIR)/external/io_netcdf \ 
               -I$(WRF_SRC_ROOT_DIR)/external/io_int \ 
               -I$(WRF_SRC_ROOT_DIR)/frame \ 
               -I$(WRF_SRC_ROOT_DIR)/share \ 
               -I$(WRF_SRC_ROOT_DIR)/phys \ 
               -I$(WRF_SRC_ROOT_DIR)/chem -I$(WRF_SRC_ROOT_DIR)/inc \ 
               -I$(OA3MCT_ROOT_DIR)/build/lib/mct \ 
               -I$(OA3MCT_ROOT_DIR)/build/lib/psmile.MPI1 \ 
               -I$(NETCDFPATH)/include \

            LIB_EXTERNAL    = \
                                 -L$(WRF_SRC_ROOT_DIR)/external/io_netcdf -lwrfio_nf \
                                 -L$(OA3MCT_ROOT_DIR)/lib -lpsmile.MPI1 -lmct -lmpeu -lscrip \
                                 -L/home/datawork-croco/datarmor-only/SOURCE_CODES/NETCDF/INTEL/lib -lnetcdff -lnetcdf

   Examples of ``configure.wrf.uncoupled`` and ``configure.wrf.coupled`` are provided in ``croco_tools/Coupling_tools``.

   .. warning:: Compiling WRF in coupled mode required a lot of memory (>3.5Go). If needed, submit a job with extra-memory to compile. 

#. To compile
   ::

         ./clean -a # clean before compilation
         cp configure.wrf.coupled configure.wrf
         ./compile em_real >& compile.coupled.log

   If compilation is successful, you will find in ``main`` the following executables:

    ``wrf.exe``
    ``real.exe``
    ``ndown.exe``
    ``tc.exe``

#. Copy them to dedicated directory (as well as your configure.wrf, in case you need to recompile)
   ::

         cd $work/TRAINING_2019/wrf/WRFV3.7.1
         mkdir exe_coupled
         cp configure.wrf exe_coupled/.
         cp main/*.exe exe_coupled/.
         cp compile.coupled.log exe_coupled/.

Compiling WW3
^^^^^^^^^^^^^

For DATARMOR training, WW3 has been compiled, and you can just copy the source and compiled files

::

        mkdir -p $work/TRAINING_2019/ww3
        cp -r $CROCO_DIR/SOURCE_CODES/WW3/github/WW3_compiled/* $work/TRAINING_2019/ww3/.

Otherwise, if you want to compile by yourself, here are the instructions:

.. note:: In ``ww3_in`` a script is provided to help you compiling: ``make_WW3_compil``. You can edit it and use it, or follow the instructions below.

#. First copy the WW3 sources
   ::

        mkdir $work/TRAINING_2019/ww3
        cp -r $CROCO_DIR/SOURCE_CODES/WW3/github/WW3/* $work/TRAINING_2019/ww3/.


#. Go to the model bin directory to perform the compilation: 

   :: 

         cd $work/TRAINING_2019/ww3/model/bin

   WW3 compilation requests 3 files: 

   * a switch file which contains the parallelisation, and the numerical parameterization setting. These swhiches are keywords listed in a so-called switch file. Many templates are provided by institutions with a suffix ``switch_*``. This file is used during compilation. Open one of the coupled example switch file: ``switch_OASOCM`` (for coupling with an ocean model) or ``switch_OASACM`` (for coupling with an atmospheric model)

     * For running in coupled mode, some switches are mandatory: 
       ``DIST MPI COU OASIS`` and ``OASOCM`` (for coupling with an ocean model) and/or ``OASACM`` (for coupling with an atmospheric model)
     * Also, the switches to interpolate in time current or wind need to be set to 0 in coupled case mode (and forced cases used to compare to coupled mode):
       ``CRT0`` ``WNT0``

   * a comp.COMPILER file
   * a link.COMPILER file

   The 2 later files contain useful options and links for compilation. You therefore need to check the ones that you will use depending on you compiler and machine settings. 

   In DATARMOR training, we will use ``comp.Intel`` and ``link.Intel`` files. 

#. Edit the compilation options in ``comp.Intel`` as follows:

   ::

      opt="-c $list -O3 -ip -xHost -no-fma -fp-model precise -assume byterecl -fno-alias -fno-fnalias -module $path_m"

  
#. First we will compile WW3 in uncoupled mode. To do that, create an equivalent switch file than ``switch_OASOCM`` but without coupling switches:

   ::

      cp switch_OASOCM switch_UNCOUPLED

   In ``switch_UNCOUPLED``, erase the following switches: ``COU`` ``OASIS`` ``OASOCM``

#. Now you are ready to setup and compile WW3: 

   ::

      ./w3_setup .. -c Intel -s UNCOUPLED
      ./w3_automake

   If compilation is successful, you will find your executables in ``../exe``, you should move these executables to a dedicated directory:

   ::

      mkdir ../exe_UNCOUPLED
      mv ../exe/* ../exe_UNCOUPLED/.

#. To compile in coupled mode, check that the ``$OASISDIR`` variable correctly refers to your OASIS compile directory, and re-setup and re-launch your compilation:

   For coupling with the ocean
   ::

      ./w3_clean -c
      ./w3_setup .. -c Intel -s OASOCM
      ./w3_automake 

   If compilation is successful, you should move your executable to a proper directory
   ::

      mkdir ../exe_OASOCM
      mv ../exe/* ../exe_OASOCM/.

   For coupling with the atmosphere
   ::

      ./w3_clean -c
      ./w3_setup .. -c Intel -s OASACM
      ./w3_automake 

   If compilation is successful, you should move your executable to a proper directory
   ::

      mkdir ../exe_OASACM
      mv ../exe/* ../exe_OASACM/.

   For coupling with both the ocean and the atmosphere, first create a ``switch_OASOCM_OASACM``
   ::
  
      cp switch_OASOCM switch_OASOCM_OASACM

   Edit it to have both OASOCM and OASACM switches
   ::

      F90 NOGRB NC4 TRKNC DIST MPI PR3 UQ FLX0 LN1 ST4 STAB0 NL1 BT4 DB1 MLIM TR0 BS0 IC2 IS0 REF1 XX0 WNT2 WNX1 RWND CRT0 CRX1 TIDE COU OASIS OASOCM OASACM O0 O1 O2 O2a O2b O2c O3 O4 O5 O6 O7

   And compile
   ::

      ./w3_clean -c
      ./w3_setup .. -c Intel -s OASOCM_OASACM
      ./w3_automake 

   If compilation is successful, you should move your executable to a proper directory
   ::

      mkdir ../exe_OASOCM_OASACM
      mv ../exe/* ../exe_OASOCM_OASACM/.


Tips in case of errors during compilation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

In case of strange errors during compilation (*e.g.* "catastrophic error: could not find ..."), try one of these solutions:

* check your home space is not full ;-)
* check your paths to compilers and libraries (especially Netcdf library)
* check that you have the good permissions, and check that your executable files (configure, make...) do are executable
* check that your shell scripts headers are correct or add them if necessary (*e.g.* for bash: ``#!/bin/bash``)
* try to exit/log out the machine, log in back, clean and restart compilation

Errors and tips related to netcdf library:

* with netcdf 4.3.3.1: need to add the following compilation flag for all models:  ``-mt_mpi``

  The error associated to a missing ``-mt_mpi`` flag is of this type: " /opt/intel//impi/4.1.1.036/intel64/lib/libmpi_mt.so.4: could not read symbols: Bad value "

* with netcdf 4.1.3: do NOT add ``-mt_mpi`` flag
* with netcdf4, need to place hdf5 library path in your environment:

::

   export LD_LIBRARY_PATH=YOUR_HDF5_DIR/lib:$LD_LIBRARY_PATH

* with netcdf 4, if you use the library splitted in 2: C part and Fortran part, you need to place links to C library before links to Fortran library and need to put both path in this same order in your LD_LIBRARY_PATH

In case of 'segmentation fault' error:

* try  to allocate more memory with "unlimited -s unlimited"
* try to launch the compilation as a job (batch) with more allocated memory


