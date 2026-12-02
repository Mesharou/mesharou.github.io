OASIS pre-processing
^^^^^^^^^^^^^^^^^^^^

In ``SCRIPTS_TOOLBOX/OASIS_SCRIPTS`` you have several scripts to help you prepare:

* WRF grid files for OASIS: ``create_oasis_grids_for_wrf.sh``
* and eventually create oasis restart files from calm or preexisting model outputs: 
  ``create_oasis_restart_from_calm_conditions.sh``
  ``create_oasis_restart_from_preexisting_output_files.sh``

This step is also performed automatically by the coupling tools when launching 
the run with submitjob.sh. 


