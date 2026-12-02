.. _paramh:

Parameter files
---------------

This file defines the compile-time array-dimensioning parameters used by CROCO.
Unlike the CPP keys in ``cppdefs.h`` (see :ref:`cppdefs`), these are Fortran
``parameter`` declarations that size arrays at compile time. Some of them are only
meaningful when a related CPP key is defined, in which case that key is noted below.

.. note::

    Parameters that are internally derived and not meant to be edited by the user
    (e.g. domain-decomposition bookkeeping, common blocks) are defined in
    ``param_dev.h``, which is included automatically at the end of ``param.h``.
    They are not listed here; see ``param_dev.h`` directly if needed.

Physical Grid Dimensions
^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 18 18 46 18

   * - Parameter
     - Requires
     - Description
     - Default value
   * - ``LLm0``
     - /
     - Number of internal grid points in the XI direction
     - ``41``
   * - ``MMm0``
     - /
     - Number of internal grid points in the ETA direction
     - ``42``
   * - ``N``
     - /
     - Number of vertical levels
     - ``32``

ABL1D
^^^^^

.. list-table::
   :header-rows: 1
   :widths: 18 18 46 18

   * - Parameter
     - Requires
     - Description
     - Default value
   * - ``N_abl``
     - ``ABL1D``
     - Number of vertical layers in the 1D Atmospheric Boundary Layer model
     - ``50``

Tides
^^^^^

.. list-table::
   :header-rows: 1
   :widths: 18 18 46 18

   * - Parameter
     - Requires
     - Description
     - Default value
   * - ``Ntides``
     - ``SSH_TIDES`` / ``UV_TIDES`` / ``POT_TIDES``
     - Number of tidal constituents
     - ``8``

Point Sources and Stations
^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 18 18 46 18

   * - Parameter
     - Requires
     - Description
     - Default value
   * - ``Msrc``
     - ``PSOURCE`` / ``PSOURCE_MASS`` / ``PSOURCE_NCFILE``
     - Maximum number of point sources / rivers
     - ``30``
   * - ``NS``
     - ``STATIONS``
     - Number of output stations
     - ``5``

Number of Tracers
^^^^^^^^^^^^^^^^^

(requires ``SOLVE3D``)

.. list-table::
   :header-rows: 1
   :widths: 18 18 46 18

   * - Parameter
     - Requires
     - Description
     - Default value
   * - ``ntrc_pas``
     - ``SOLVE3D``
     - Number of passive tracers
     - ``1`` if ``PASSIVE_TRACER`` is defined, else ``0``
   * - ``ntrc_subs``
     - ``SOLVE3D`` && ``SUBSTANCE``
     - Number of advected SUBSTANCE tracers, neither fixed nor benthic
     - ``0``
   * - ``ntfix``
     - ``SOLVE3D`` && ``SUBSTANCE``
     - Number of fixed (benthic) SUBSTANCE tracers
     - ``0``
   * - ``ntrc_substot``
     - ``SOLVE3D``
     - Total number of SUBSTANCE tracers (``ntrc_subs`` + ``ntfix``)
     - auto-derived
   * - ``NSAND``
     - ``SOLVE3D`` && ``SEDIMENT``
     - Number of sand sediment classes
     - ``2``
   * - ``NMUD``
     - ``SOLVE3D`` && ``SEDIMENT``
     - Number of mud sediment classes
     - ``0``
   * - ``NGRAV``
     - ``SOLVE3D`` && ``SEDIMENT``
     - Number of gravel sediment classes (not yet implemented)
     - ``0``
   * - ``ntrc_sed``
     - ``SOLVE3D``
     - Number of sediment tracer classes (``NSAND`` + ``NMUD`` + ``NGRAV``)
     - auto-derived
   * - ``NST``
     - ``SOLVE3D``
     - Number of sediment (tracer) size classes (alias of ``ntrc_sed``)
     - auto-derived

Sediment Bed Layers
^^^^^^^^^^^^^^^^^^^

(requires ``SOLVE3D``)

.. list-table::
   :header-rows: 1
   :widths: 18 18 46 18

   * - Parameter
     - Requires
     - Description
     - Default value
   * - ``NLAY``
     - ``SOLVE3D`` && ``SEDIMENT``
     - Number of layers in the sediment bed
     - ``1``
   * - ``ksdmax``
     - ``SOLVE3D`` && ``MUSTANG``
     - Maximum number of layers in the sediment bed
     - ``10``
   * - ``Agrif_lev_sedim``
     - ``SOLVE3D`` && ``SEDIMENT`` && ``AGRIF``
     - AGRIF nesting level used for sediment
     - ``0``

Sediment Layers (SL)
^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 18 18 46 18

   * - Parameter
     - Requires
     - Description
     - Default value
   * - ``N_sl``
     - /
     - Number of sediment layers (SL)
     - ``0``

Bottom Stress Fast Time Stepping
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 18 18 46 18

   * - Parameter
     - Requires
     - Description
     - Default value
   * - ``inc_faststep_max``
     - ``BSTRESS_FAST``
     - Maximum time increment, in 3D fast time steps, for computing bottom stress
     - ``10``

MPI / OpenMP Domain Decomposition
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Values depend on which of ``MPI`` or ``OPENMP`` is defined:

.. list-table::
   :header-rows: 1
   :widths: 18 18 46 18

   * - Parameter
     - Requires
     - Description
     - Default value
   * - ``NP_XI``
     - ``MPI``
     - Number of MPI subdomains in the XI direction
     - ``1``
   * - ``NP_ETA``
     - ``MPI``
     - Number of MPI subdomains in the ETA direction
     - ``4``
   * - ``NNODES``
     - ``MPI``
     - Total number of MPI processes / nodes (``NP_XI`` x ``NP_ETA``)
     - auto-derived
   * - ``NPP``
     - /
     - Maximum allowed number of parallel threads
     - ``1`` with ``MPI``, ``4`` with ``OPENMP``, ``1`` otherwise
   * - ``NSUB_X``
     - /
     - Number of shared-memory subdomains in the XI direction
     - ``1`` (always)
   * - ``NSUB_E``
     - /
     - Number of shared-memory subdomains in the ETA direction
     - ``1`` with ``MPI``, ``NPP`` with ``OPENMP`` or neither
