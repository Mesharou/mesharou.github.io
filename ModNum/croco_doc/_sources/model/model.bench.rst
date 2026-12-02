***********
Test Script
***********

.. note::

   This section describes how to use the script for testing the CROCO code on 
   different configurations and hosts.

Introduction
============

This script allows executing and evaluating the performance of the CROCO code 
on various setups:

* **Execution modes**: Sequential, MPI, OpenMP, debug or standard optimizations
* **Hosts**: Runs on different architectures
* **Tests performed**:

  * Checking parallel reproducibility
  * Checking restartability
  * Non-regression testing by comparing with a reference version
  * Performance analysis (scalability, execution time)
  * Visualization of physical results

It uses the concepts of :

* **cases** : The cases to run (BASIN, SOLITON...) and some case size changing
  the grid size (eg. BASIN-LARGE, BASIN-HUGE).
* **variants** : The parallelization mode (openmp, mpi, gpu) with specification
  on the resources to use because CROCO needs to be rebuilt for every case du to
  some currently static definitions in the CROCO code on the use of those 
  resources.
* **hosts** : The specific adaptation to make for the host you are running on.

All the options are passed through `json` files wholly configurable.

The benchmarking script is used to compare CROCO on various tests
configurations including the ones provided in the TEST_CASES directory
and listed in the :ref:`review of test cases <testcasesreview>`.
Each test case is defined by its own setup files
(``cppdefs_<CASE>.h``, ``param_<CASE>.h`` and ``croco_<CASE>.nml``) located
in its ``TEST_CASES/<CASE>/`` subdirectory.

The benchmarking script is in BENCH folder : ``BENCH/bench-croco.py``. A lot of 
options are available and detailed in this documentation.


Requirements
============

As it will build CROCO for you, you will need to have the basic CROCO
dependencies available (see 
:ref:`CROCO system requirements <crocosystemrequirements>`). 
Including MPI, OPENMP or OPENACC if you want to use it.

Additionaly, you will have to install python packages listed in 
``requirements.txt``. Be careful to use a python version >= 3.10.

If you already have an activated venv

.. code-block:: bash

    pip install -r requirements.txt

Otherwise you first needs to create a ``virtualenv`` :

.. code-block:: bash

    # only the first time
    python3 -m venv venv
    # for every terminal used to run the bench script
    source venv/bin/activate
    # only once
    pip install -r requirements.txt

Usage
=====

Running the tests
-----------------

To execute the script with a predefined set of configurations:

.. code-block:: bash

    # simplest way
    ./bench-croco.py

    # use your own config file
    ./bench-croco.py -C config-mine.jsonc


It will run the `cases` and `variants` combination defined in 
`default_selection` of the config file.

You can also choose by hand some of those :

.. code-block:: bash

    # just a single
    ./bench-croco.py --case BASIN --variants sequential

    # or many
    ./bench-croco.py --case BASIN,BASIN-LARGE --variants sequential,openmp-4,mpi-4


Script options
--------------

The testing script comes with a lot of options, you can list them all with the
following command:

.. code-block:: bash

    ./bench-croco.py -h

More details on each capability are given in the following sections.

Use a specific configuration file
*********************************

The default configuration file is ``BENCH/config.jsonc``. It contains all the
available cases, variants and host. If you want to run a new test case 
configuration, you will have to add it in this file.

A specific configuration file can be provided.

Example :

.. code-block:: bash

    # use your own config file
    ./bench-croco.py -C config-mine.jsonc
    # or equivalent 
    ./bench-croco.py --config config-mine.jsonc

Details on the configuration file are in 
:ref:`configuration file section <config_file>`.

.. tip::

    Configuration file can be splitted in subdirectory mode by merging several 
    subfiles.

    In the main `config.jsonc` file, the inclusion is described by the `imports`
    section.

    See also :ref:`imports section <config_file_imports>`.


Select cases, variants, host
****************************


The default cases run are BASIN and BASIN-LARGE. 
You can select the case you want to run.

Example :

.. code-block:: bash

    # use a specific case
    ./bench-croco.py -c CANYON_STRAT
    # or equivalent
    ./bench-croco.py --cases CANYON_STRAT

The default variants run are @cpu which is a :ref:`meta_variant <meta_variant>` 
defined in the configuration file. You can select a specific variant you want 
to run.

Example for the variant mpi-2 (MPI using 2 cores) :

.. code-block:: bash

    # use a specific variant
    ./bench-croco.py -v mpi-2
    # or equivalent 
    ./bench-croco.py --variants mpi-2

.. _configure_your_host:

If you want to adjust options to your host, you can specify a host.
If you want to add your specific host, you can add it in the configuration file 
or in a new file in the hosts directory.

Example to use "bigfoot" host options:

.. code-block:: bash

    # use your own config file
    ./bench-croco.py --host bigfoot


.. tip:: 
    
    **Wildcards**

    You can also use wildcards for `case` and `variant` to select them. For
    example below to run all BASIN* cases and all OpenMP variants :

    .. code-block:: bash

        ./bench-croco.py --cases 'BASIN*' --variants 'openmp-*'

.. _meta_variant:

.. tip:: 
    
    **Meta variants**

    You will notice in the `config.jsonc` file the definition of `meta_variants`
    which allow you to define sets of variants which you might use often for 
    your run.

    For example :

    .. code-block:: json-object

        "meta_variants": {
        "@debug": ["sequential", "mpi-2", "mpi-4", "openmp-2", "openmp-4"],}

    Then you can just use them easily:

    .. code-block:: bash

        ./bench-croco.py --cases BASIN --variants @debug

    And you can remove some of the elements by using '-' :

    .. code-block:: bash

        ./bench-croco.py --cases BASIN --variants @debug,-openmp-4


.. tip:: 
    
    **Meta case**

    If you want to simply run all available cases and all variants, you can 
    just:

    .. code-block:: bash

        ./bench-croco.py --cases @all --variants @all
        # you can remove some of the elements by using '-' :
        ./bench-croco.py --cases @all,-BASIN-LARGE --variants @all
        # you can also use wildcard in the expr for removing :
        ./bench-croco.py --cases '@all,-BASIN-*' --variants '@all,-openmp-*'

    You can also defined your own meta-case in your specific configuration file.


Select the modes to run
***********************

The script run in steps. The available steps are :

* build : code compilation for each case and variant
* run : run simulation for each case and variant
* check : perform comparison with a reference 
* plotperf : performance plot to show runtime of each variant
* trackperf : track performance runtime of each variant and cases in one 
  summary file
* plotphy : physical plot using python script specified in case config
* plotraw : plot raw map of variables at start/middle/end of simulation.
* animraw : same plot as mesh with an animation over the simulation.

The default steps are build,run,check,plotperf.

You can specify the steps you want to run.

Example:

.. code-block:: bash

        ./bench-croco.py --cases BASIN -s build,run
        #or 
        ./bench-croco.py --cases BASIN --steps build,run


Build options
*************

The first step run by the script is the build one. 

For each case and each variant, CROCO will be compiled in the corresponding 
:ref:`rundir <rundir>`.

The script use jobcomp script to build croco executable. Example:

.. code-block:: bash

        ./bench-croco.py --cases BASIN -s build

If you rebuild a case you have already built, the script won't rebuild it.
To force a rebuild, you can add ``-r`` or ``--rebuild`` in the command line.
Example:

.. code-block:: bash

        ./bench-croco.py --cases BASIN -s build --rebuild

By default, the script use ``-j 4`` option to compile in parallel.
You can adjust this behavior with the option ``-j`` or ``--jobs`` in the 
command line.

Example:

.. code-block:: bash

        ./bench-croco.py --cases BASIN -s build --jobs 1


.. warning::

    Note that with AGRIF activated, code won't compile in parallel as -j 
    option is set to 1 in jobcomp.



Run options
***********

By default, **each run is done only one time**. To do performance tests, you can 
perform each run several time by specifying the number of times you need in 
the command line using ``-R`` or ``--runs`` options.

Example:

.. code-block:: bash

        ./bench-croco.py --cases BASIN -R 5


If you run tests on an host without sufficient resources to run a specific 
variant, this one can be automatically skipped by adding the option ``-a`` 
or ``--auto-skip`` in the command line. 

Example:

.. code-block:: bash

    ./bench-croco.py --cases @all --variants @all -r --auto-skip


.. _data_root_path:

Some tests requires external datasets (mostly large Netcdf files). 
This is the case for the predefined configurations REGIONAL and COASTAL.
You can download the needed datasets to run test in the Download 
section:  https://www.croco-ocean.org/download/.

Once you have the files on the host you are running, you can specify its path 
in the command line using ``--data-root-path``. 
In this case, specified path should contain cases specific directories 
(croco_files_path in :ref:`case config file <case_config_file>`).

Example:

.. code-block:: bash

    ./bench-croco.py --cases BENGUELA_LR* --data-root-path /my/data/path

.. note::

    The option ``--data-root-path`` is not required for all analytical cases 
    which does not need large external datasets.

.. tip::

    You can run BENGUELA_LR* and VILAINE configurations using datasets available
    here : https://data-croco.ifremer.fr/CI/CI_CROCO.tar.gz

    Once you have download the archive, extract it and put in 
    ``--data-root-path`` the path toward the directory


Check options
*************

When all cases and variants are done, you can perform the check step.

For each case, this step will compare netcdf file resulting of each variant with
the file resulting of the reference variant (by default sequential).

You can specify another variant than sequential using ``--compare-to`` option.

Example:

.. code-block:: bash

    ./bench-croco.py -v sequential-ifort,mpi-ifort-4 --compare-to sequential-ifort

By default, comparison is made over netcdf results file. A more precise option 
is available through the option ``--cvtk``. This enable usage of CVTK_DEBUG 
cppkey for comparison with a reference and track difference directly in the 
code.


For some reason, the reference sequential run can cost a lot to produce if the
case is large. In order not to redo it all the time, you can use two approach :

The simpler one consist in making the run a first time to get the reference data
generated then to run without `sequential`:

Example:

.. code-block:: bash

    # first time
    ./bench-croco.py --cases @all --variants @all
    # others
    ./bench-croco.py --cases @all --variants '@all,-sequential'


The other approach consist in producing a reference directory which can be
zipped and uploaded somewhere. This can be done using ``--build-ref`` and then
``--use-ref`` options.

Example:

.. code-block:: bash

    # first time
    ./bench-croco.py --cases @all --variants @all --build-ref ./croco-refs-2025-02
    # others
    ./bench-croco.py --cases @all --variants @all --use-ref ./croco-refs-2025-02

.. note::

    An existing reference directory will be kept by default.
    The option ``--force-ref`` allow you to overwrite it.


Performance options
*******************

When all cases and variants are done, you can perform the plotperf and the 
trackperf steps.

In order to perform correct performance measurement you can ask `bench-croco.py`
to repeat several times the run to get some error bars. 

By default it makes only a single run per case/variant.

You can set it to 5 by using `-R` or `--runs` options:

.. code-block:: bash

    ./bench-croco.py --case BASIN --variants @all --runs 5

By default, when plotting and tracking performance results, the scripts will 
search for all results corresponding to the case in the result directory. 
You can avoid loading previous results by using ``-N`` or ``--no-previous``.
The loaded previous results are saved in a specific directory named 
`imported_previous_runs`.

When plotting performance results (step plotperf), the script saved figures in
each case directory illustrating runtime distribution.

When tracking performance results (step trackperf), the script saved a CSV file
with the summary of mean runtimes for each case and variant and the 
corresponding run date. 
To load an history of runtime, you can specify
a previous tracking summary file using `-l` or `--load-perf`.
In this case, the new summary will concatenate previous and new runtimes.

Example of usage :

.. code-block:: bash

    ./bench-croco.py --case BASIN --variants @all -s build,run,trackperf -l history.csv

Example of summary file created :


.. code-block:: text

    date,case,variant,mean
    2025-06-17_07-32-21,BASIN,sequential,32.57498380698962
    2025-06-17_07-32-21,BASIN,mpi-4,14.954413424013184
    2025-06-17_07-44-06,BASIN,sequential,32.80613322299905
    2025-06-17_07-44-06,BASIN,mpi-4,16.081577548990026

.. _rundir:

Working and results directories options
***************************************

The script will build CROCO for each `case/variant` in the workdir (`./rundir`
by default). You can specify another directory using ``-w`` or 
``--workdir`` option.

The results are stored in `./results` (by default).
You can specify another directory using ``--results`` option.

The script will keep the results of each run by `{hostname}-{date}` but you can
also ask the script to add a given name if you are making different tries
`{title}-{hostname}-{date}` .

.. code-block:: bash

    # while you are developping your optimizations (trash dir)
    ./bench-croco.py --title dev
    # Produce clean final perf ready for paper
    ./bench-croco.py --title final-perf


You can also remove date from the folder name by using 
``--no_date_in_result_dir`` option. 

.. code-block:: bash

    ./bench-croco.py --title mytest --no_date_in_result_dir



Reporting
*********

If you want to run `bench-croco.py` for validation and get a summary report
on what is valid or not, you can simply add ``--report`` to the command line :

.. code-block:: bash

    ./bench-croco.py --case @all --variants @all -r --report


You will get an output like :

.. code-block:: bash

    ------------------------------- REPORT SUMMARY ---------------------------------
    CASE-VARIANT                      Build     Run           Check   Plotphy
    SOLITON-sequential                None      True          True    None
    SOLITON-openmp-2                  None      True          True    None
    SOLITON-LARGE-sequential          None      True          True    None
    SOLITON-LARGE-openmp-2            None      True          True    None

Plus the results stored in `status_report.json`.

.. note::

    The option ``--report`` automatically add the option ``--continue`` which 
    allows the script to continue instead of stopping on first error.

    You can therefore used ``--continue`` without ``--report`` option.



Html navigation
***************

You can ask `bench-croco.py` to generate a html treeview report by 
adding ``--html``.

You can also ask for a general html report of all the results directory with 
the option ``--globalhtml``. In this case bench steps are not run and the 
scripts will only browse all the previous runs in the results directory.


Debug option
************

You can add ``--debug`` option to your command line. This will add debug 
compilation option defined in the :ref:`host config file <host_config_file>`.

To avoid long unnecessary simulations, this will also limit the number of time 
steps to **6** and modify the CROCO output to write every timesteps.

This option is helpfull for CROCO developpers.

Restart option
**************

You can add ``--restart`` option to your command line. This will run the 
reference variant once and after all the variant in restarted mode using the 
restart file generatad by the reference variant.

The check steps will then verify the restartability of the case.

To avoid long unnecessary simulations, this will also limit the number of time 
steps to **6**.



Configuration files structures
==============================

.. _config_file:

The configuration file ``config.jsonc`` contains all the available cases, 
variants and hosts known by `bench-croco.py` script.

If you want to add a new case, a new variant or a new host, you must add it in 
the configuration.


.. _config_file_imports:

Imports
-------

You will notice at the head of the configuration file the `imports` section
which allow to split the config file in multiple sub files and merge them
at loading time.

.. code-block:: json-object

  ///////////////////////////// IMPORTS ///////////////////////////////////////
  "imports": {
    "hosts": ["config.d/hosts/*"],
    "cases": ["config.d/cases/*"],
    "variants": ["config.d/variants/*"],
  },

This is usefull for exemple for the `hosts` and `cases` definitions as it 
permits a user to define its own hosts without requirement to patch the files 
tracked by git and to keep its definition for himself until he finally decide 
to commit it.


.. _case_config_file:

Case
----

For each case configuration, a specific file is added in the config.d/cases/ directory.
You can browse this directory to explore how cases are configured.

.. tip::

    For one configuration, you can put several cases to 
    change cppkeys or domain definition.

    For example, for REGIONAL configuration, several cases are defined :

    * BENGUELA_LR_TIDES_BULK
    * BENGUELA_LR_AGRIF_2WAY
    * ...

Each case can contains the following keys :

* title: string, the title you will have in plot 
* case: string, the cppkeys activated for the case
* splitting: dict, used with mpi or openmp variants to distribute resources 
  along xi/eta axis. Note that if a splitting is not available for the number 
  of processors you ask, the variant will be automatically skipped
* patches: dict, see :ref:`Case Configuration patching <patching_files>`
* check_outputs: list of strings, list of files used for check step 
  (example : ["basin_his.nc"])
* croco_files_path: string[**optionnal**], path toward external dataset in 
  the given :ref:`data_root_path <data_root_path>`
* plotphy : dict, [**optionnal**], used with plotphy step to produce a 
  physical plot, must contains : `plotphy_script` (string, name of the python 
  script to use) and `plotphy_script_input` (string, name of the file to use in 
  script argument) and optionnaly `plotphy_script_options` (string, arguments
  passed to `plotphy_script`)
* nml_file: string[**optionnal**], namelist file of the case, default is
  ``TEST_CASES/<CASE>/croco_<CASE>.nml``
* cppdefs_file: string[**optionnal**], pre-resolved single-case cppdefs.h to
  use for the build, default is ``TEST_CASES/<CASE>/cppdefs_<CASE>.h``
* param_file: string[**optionnal**], pre-resolved single-case param.h to use
  for the build, default is ``TEST_CASES/<CASE>/param_<CASE>.h``
* unsupported: list of strings[**optionnal**], list of unsupported option or
  variant (example : ["restart","openmp"]).
* cppkeys: dict[**optionnal**], to list cppkeys to activate or deactivate for
  this case.


Variant
-------

Each variant can contains the following keys :

* configure: variant options to add to the configure command line
* tuning_familly: "gnu", "intel" or "nvfortran"
* environ : if a specific environment variable is needed
* command_prefix : if a prefix is needed
* unpack : to avoid to repeat for each threads number variables can be unpacked 
  at runtime (See also :ref:`Variables <variable>`)
* requires : to defined the number of cpu/gpu needed

Sequential, mpi-*, openmp-* and openacc variants are already defined, 
in config.d/variants directory.

.. _host_config_file:

Host
----

Each host configuration can contains the following keys :

* resources: to list the cpu and gpu available on the host
* tuning: to list options [extra, standard, debug, mpi_option] for gnu, intel 
  and nvfortran
* environ[**optionnal**]: if you need specific variable
* hwloc_bind[**optionnal**]: if you need options for openmp or mpi

A default configuraion is given in config.jsonc in host @default.

.. _patching_files:

Case Configuration patching
---------------------------

You will notice in the cases configuration files (`config.d/cases/*`) that there
is a patching part which explain how to modify the CROCO
configuration files to get the case setted up.

As an example, the patching to increase the domain size can be done by :

.. code-block:: json-object

    "patches": {
    // Define a file to patch
    "param.h": {
        // Patch mode
        "mode": "replace",
        // What to replace (expected to be present)
        "what":    "      integer, parameter :: LLm0 = 60",
        // By what to replace
        "by":      "      integer, parameter :: LLm0 = 200",
        // Description to be printed in the terminal when applied
        "descr":   "Set LLm0 = 200"
    },
    },

.. tip::
    
    It can also contains an array of patch elements if needs to change
    several things in the same file.

    Example :

    .. code-block:: json-object

        "patches": {
            // Change the size of the mesh
            "param.h": [{
                "mode": "replace",
                "what":    "      integer, parameter :: LLm0 = 60",
                "by":      "      integer, parameter :: LLm0 = 200",
                "descr":   "Set LLm0 = 200"
            },{
                "mode": "replace",
                "what":    "      integer, parameter :: MMm0 = 50",
                "by":      "      integer, parameter :: MMm0 = 200",
                "descr":   "Set MMm0 = 200"
            }],
            // Change the time step in the case namelist
            "TEST_CASES/BASIN/croco_BASIN.nml": {
                "mode": "replace",
                "what":    " dt = 9600",
                "by":      " dt = 2400",
                "descr":   "Set stepping (dt=2400)"
            }
        },

Available mode of patching are :

* replace
* insert-before
* insert-after
* insert-after-before
* insert-at-begin
* insert-at-end

Each patch must be filled with a dictionnary called `rule` with the following
keys :

* "mode" (str, required): One of listed modes above.
* "what" (str, required): The line to match (after normalization) for certain 
  operations.
* "by" (str): Line used in 'replace' mode.
* "insert" (str or list): Line(s) to insert in 'insert-before', 'insert-after',
  'insert-after-before' modes.
* "after" (str, required for 'insert-after-before'): The line after which to 
  insert.
* "before" (str, required for 'insert-after-before'): The line before which to 
  insert.
* "descr" (str, optional): Description of the rule for logging

.. _variable:

Variables in variant configuration
----------------------------------

You might notice in the configuration file the use of some variables to be
replaced at parsing time on the form of : `{tuning.gnu}` or `{task}`.

It avoids duplicating too many entries in the file (ex: mpi-2, mpi-4, mpi-8...).

You will mostly find them at two places : 

- On the cases to unpack kind of template not to fully duplicate all cases for
  OpenMP and MPI.
- To inject some values from `host` into the `jobcomp-configure` call.
- To inject the mpi extra options in `command_prefix`.


Not implemented yet
===================

The script can not perform XIOS and coupled cases using OASIS yet.

Theses features are planned to be add in the future.


Frequently Asked Questions (FAQ)
================================

Below are some frequently asked questions about the CROCO test script.

Can I use intel compiler ?
--------------------------

Yes you can, you will only have to check the tuning option for intel are given 
in host file and that the variant you used have the "tuning_familly": "intel".
And of course intel compiler must be available in the host you used.

Does --cvtk option available with --debug and --restart ?
---------------------------------------------------------

Yes you can run tests with all these options at the same time. Therefore,
if the run failed due to non reproducibility or non restartability with 
``--cvtk`` option, the ``--continue`` or ``--report`` options will not work 
and the script will exit at the first fail.

How can I run a simple analytical case ?
----------------------------------------

One of the most simple use of the script is :

.. code-block:: bash

    ./bench-croco.py -c BASIN -v sequential

This command is running the BASIN case in sequential. 
If you encounter errors, check if the default host is corresponding to 
your machine. If not, you can configure your own host.  
See also : 
:ref:`host <configure_your_host>`

For a list of available analytical cases, you can search in config.d/cases
the JSONC files for each configurations.

You can also search in the :ref:`review of test cases <testcasesreview>`.

How can I run a realist case ?
------------------------------

Code is provide with realist configurations defined in files
regional.jsonc and coastal.jsonc.
To run them, you will need external datasets available at the url
https://data-croco.ifremer.fr/CI/CI_CROCO.tar.gz.

Once you have download the archive, extract it and put in 
``--data-root-path`` the path toward the directory

.. code-block:: bash

    ./bench-croco.py -c BENGUELA_LR*,VILAINE -v mpi-4 --data-root-path /my/data/path

See also : :ref:`data_root_path <data_root_path>`

Can I define a new test based on an existing configuration ?
------------------------------------------------------------

Yes.

If your configuration fit with one already provided in the TEST_CASES
directory, you will need to add your sub-test in the jsonc file corresponding
to the configuration (example basin.jsonc or canyon.jsonc). Then you will
have to complete the :ref:`case config file <case_config_file>`.

For example, you can choose wich cppkeys you want to activate or deactivate

.. code-block:: 

    "cppkeys": {
        "FRC_BRY": true,
        "BULK_FLUX": true,
        "GLS_MIXING": true,
        "LMD_MIXING": false,
    },

You can also specify other setup files (namelist, cppdefs.h or param.h) if
the default ones for this configuration do not fit your needs.

.. code-block::

    "nml_file": "TEST_CASES/MY_CASE/croco_My_awesome_case.nml",
    "cppdefs_file": "TEST_CASES/MY_CASE/cppdefs_My_awesome_case.h",
    "param_file": "TEST_CASES/MY_CASE/param_My_awesome_case.h",

If you need external datasets, do not forget to put the path in 

.. code-block:: 

    "croco_files_path": "MY_PATH",


Can I define a new test NOT based on an existing configuration ?
----------------------------------------------------------------
    
Yes.

If your test is a whole new configuration, you will have to :

* create a new ``TEST_CASES/<CASE>/`` subdirectory containing the setup
  files of the case : ``cppdefs_<CASE>.h``, ``param_<CASE>.h`` and
  ``croco_<CASE>.nml``
* add corresponding :ref:`case config file <case_config_file>` in
  config.d/cases.


How can I get help ?
--------------------

For further assistance, refer to the documentation or contact the development 
team.

Conclusion
==========

This script provides full automation of CROCO tests, simplifying performance 
evaluation and simulation validation.

For any questions, post on the user forum or contact the development team.



