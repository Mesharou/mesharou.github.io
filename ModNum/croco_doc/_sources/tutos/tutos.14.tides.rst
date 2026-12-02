Adding tides
============

Using the method described by :cite:t:`flather_note_1976`, CROCO is able to 
propagate the different tidal constituents from its lateral boundaries. 

To do so, you will need to add the tidal components to the forcing file, and 
define the following cpp keys ``TIDES``, ``SSH_TIDES``, ``UV_TIDES`` and 
``POT_TIDES`` and choose between the two methods available
(:ref:`TIDES_MAS <tide-mas-method>` or :ref:`classical <tide-classic-method>`,
see the :doc:`../model/model.tide` page for details).

Then recompile the model using jobcomp. 

To work correctly, the model should use the 
characteristic method open boundary radiation scheme (cpp key ``OBC_M2CHARACT`` 
defined).

.. warning:: 
   
   To get a clean signal you need to provide harmonic components from both 
   tide elevation and tide velocity. In case you don't have velocity harmonics 
   (not defined ``UV_TIDES``) a set of reduced equation is available to 
   compute velocity from SSH (``OBC_REDUCED_PHYSICS``) 

Pre-processing
--------------

To create a tidal forcing file:

* If you are using Matlab croco_tools, follow the dedicated tutorial in 
  https://croco-ocean.gitlabpages.inria.fr/croco_tools/
* If you are using Python croco_pytools, follow the dedicated tutorial in
  https://croco-ocean.gitlabpages.inria.fr/croco_pytools/




Compiling
---------

You can start from the default configuration COASTAL that contains tides. 
   ::

        cp ~/croco/croco/TEST_CASES/REALIST_EXAMPLES/cppdefs_COASTAL.h cppdefs.h
        cp ~/croco/croco/TEST_CASES/REALIST_EXAMPLES/param_COASTAL.h param.h
        cp ~/croco/croco/TEST_CASES/REALIST_EXAMPLES/croco_COASTAL.nml croco.nml
        cp ~/croco/croco/OCEAN/jobcomp .



#. Edit ``cppdefs.h`` for defining tides:
   ::

                              /* Open Boundary Conditions */
            # ifdef TIDES
            #  define M2FILTER_NONE
            #  define SSH_TIDES
            #  define UV_TIDES
            #  define POT_TIDES
            #  define TIDES_MAS
            #  ifndef UV_TIDES
            #   define OBC_REDUCED_PHYSICS
            #  endif
            #  define TIDERAMP
            # endif
            # define OBC_M2CHARACT
            # undef  OBC_M2ORLANSKI
            # define OBC_M3ORLANSKI
            # define OBC_TORLANSKI
            # undef  OBC_M2SPECIFIED
            # undef  OBC_M3SPECIFIED
            # undef  OBC_TSPECIFIED
        

#. Check/Edit ``param.h`` number of tide components:
   :: 

            !----------------------------------------------------------------------
            ! Tides
            !----------------------------------------------------------------------
            #if defined SSH_TIDES || defined UV_TIDES || defined POT_TIDES
            ! Number of tides
                  integer, parameter :: Ntides = 8
            #endif

   .. warning:: 
      
      The number of tide components must be coherent with the one 
      defined in ``crocotools_param.m`` or in ``tides.ini``

#. Re-compile the model:
   ::

        ./jobcomp > jobcomp_tide.log

Running
-------

Check the forcing file path (``frcname``) used in the croco namelist, see the
:ref:`grid and forcing files<namelist-grid-forcing-files>` section:
   ::

        &croco_forcing
          ! Surface/tidal forcing file.  Read when the active CPP combination
          ! requires an external forcing file (TIDES, surface fluxes, MRL_WCI
          ! with external wave data, etc.).  See croco_namelist.F90 for the full
          ! condition.
          frcname = "CROCO_FILES/croco_frc.nc"
        /

Run the model as before.

