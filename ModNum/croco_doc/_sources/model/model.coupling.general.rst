OASIS philosophy 
================

OASIS libraries 
---------------

OASIS-MCT libraries are:

* **psmile** for coupling
* **mct** (Argonne National Laboratory) for parallel exchanges
* **scrip** (Los Alamos National Laboratory) for interpolations

Functions provided by the OASIS-MCT framework are:

.. note :: ``oasis_`` / ``prism_`` are new/old names for backward compatibility, both useable

* Initialization and creation of a local communicator for internal parallel computation in each model: 

  * oasis_init_comp / prism_init_comp_proto
  * oasis_get_localcomm / prism_get_localcomm_proto

* Grid data definition for exchanges and interpolations:

  * oasis_write_grid
  * oasis_write_corner
  * oasis_write_area
  * oasis_write_mask
  * oasis_terminate_grids_writing

* Partition and exchanged variables definition:

  * oasis_def_partition / prism_def_partition_proto
  * oasis_def_var / prism_def_var_proto
  * oasis_enddef / prism_enddef_proto

* Exchange of coupling fields:

  * oasis_get / prism_get_proto
  * oasis_put / prism_put_proto

* Finalization:

  * oasis_terminate / prism_terminate_proto


These OASIS3-MCT intrinsic functions are called in each model involved in the 
coupling. **Initialization** phase, **Definition** phase, and **Finalization** phase 
are called only once in each simulation while **Exchange** phase is called every time step.
The effective exchanges are done only at specified times, defined by the coupling 
frequency, although the **Exchange** phase is called every model time step. The 
coupling frequency is controlled through the OASIS3-MCT namcouple.

Coupling sequence 
-----------------

The frequency of exchanges between two models is defined by the **coupling time step**. 

The **coupling time step** must be a multiple of the model's time steps. An example of 
a coupling sequence is pictured in the following Figure. In this example, the coupling 
time step is defined at 360s for both models. The wave model time step is 90s so it 
will exchange every 4 time steps. The ocean model time step is 180s so it will exchange 
every 2 time steps.

Another coupling parameter defined in the namcouple is the **lag**. It is used by the 
OASIS coupler to synchronize the ``send`` and ``receive`` functions. The lag must be 
defined for each model at the same value than its own time step. For instance:

* WAVE to OCEAN ``lag = dt wave = 90``
* OCEAN to WAVE ``lag = dt ocean = 180``

.. image:: figures/cpl_scheme_pour_doc.png

Therefore, ``receive`` and ``send`` functions must be set simultaneously in the 
model codes. OASIS will send the fields at the appropriate time, thanks to the lag 
defined in the namcouple.

The coupling sequence in each model is:

=============================== ===================================
initialization                  ``oasis_time = 0``
reception of coupled fields     ``rcv(oasis_time)``
model time stepping             computation ``t -> t+dt``
sending of coupled fields       ``snd(oasis_time)``
increment of coupling time      ``oasis_time = oasis_time + dt``
=============================== ===================================

OASIS will exchange fields (get/put) if the time corresponds to a coupling time 
step, *e.g.* if:

* ``oasis_time`` corresponds to a coupling time step for get
* ``oasis_time + lag`` corresponds to a coupling time step for put

=============== =============
IN THE MODEL    IN OASIS
=============== ============= 
receive (date)  get(date)
send(date)      put(date+lag)
=============== =============

OASIS is also able to store fields from a model if a time transformation is requested 
in the namcouple (keyword ``LOCTRANS + type of transformation``, see next section). 
OASIS will store the fields until a coupling time step is reached then it will apply 
the time transformation, interpolate the field spatially as specified in the namcouple, 
and exchange the field with the other model.

Restart files
-------------

As the reception of coupled fields is called before model computation, you need to 
create **restart files** for the coupler containing initial or restart fields for the 
first-time step. 

These **restart files** are for OASIS, and therefore need variable names 
corresponding to OASIS ``namcouple`` coupled fields. The initial files for OASIS are 
named ``oasis_oce.nc`` and ``oasis_wave.nc`` in the example shown in the Figure
above. ``oce_ini`` and ``wave_ini`` are not related to OASIS; they are usual 
initialization or restart files from your oceanic and wave model; *e.g.* in 
CROCO, ``oce_ini`` is ``croco_ini.nc``, and in WW3, ``wave_ini`` is ``restart.ww3``).

Summary of the restart files:

* ``oasis_oce.nc``, ``oasis_wave.nc``: restart files for OASIS, you need to create 
  them at the beginning of the run, OASIS will overwrite them at the end of the run, 
  and they will be available for the next restart
* ``oce_ini``, ``wave_ini``: correspond to ``croco_ini.nc``, ``restart.ww3``. 
  These are your ocean and wave model initial or restart files


**Practical example of the coupling sequence pictured in the above Figure:**

::

 oasis_time = 0
 #1 => get field from oasis_wave.nc
 rcv(0) => in oasis: get(0)       
 #2 => timestepping           
 t = 0+dt = 0+180 = 180                      
 #3 => 180 is not a coupling time step, do nothing
 snd(0) => in oasis: put(0+lag) = put(0+180) = put(180) 
 oasis_time = oasis_time+dt = 0+180 = 180
 #4 => 180 is not a coupling time step, do nothing
 rcv(180) => in oasis: get(180)      
 #5 => timestepping
 t = 180+dt = 180+180 = 360
 #6 => 360 is a coupling time step, put field
 snd(180) => in oasis: put(180+lag) = put(180+180) = put(360)


Interpolations
--------------

The OASIS3-MCT coupler can process time transformations and 2D spatial interpolations 
of the exchanged fields.
The 2D spatial interpolation, requested if models have different grids, is performed 
by the **scrip** library using ``SCRIPR`` keyword in the ``namcouple``. Available 
interpolation types are:

=============== =================================================================
``BILINEAR``    interpolation based on a local bilinear approximation
``BICUBIC``     interpolation based on a local bicubic approximation
``CONSERV``     1st or 2nd order conservative remapping
``DISTWGT``     distance weighted nearest-neighbor interpolation (N neighbors)
``GAUSWGT``     | N nearest-neighbor interpolation weighted by their distance 
                | and a Gaussian function
=============== =================================================================

See the OASIS manual for detailed information.

Time transformations can also be performed by OASIS using ``LOCTRANS`` keywork 
in the ``namcouple``. Available transformations are:

=============== ====================================================================
``INSTANT``     no time transformation, the instantaneous field is transferred
``ACCUMUL``     the field accumulated over the previous coupling period is exchanged
``AVERAGE``     the field averaged over the previous coupling period is transferred
``T_MIN``       | the minimum value of the field for each source grid point over the 
                | previous coupling period is transferred
``T_MAX``       | the maximum value of the field for each source grid point over the 
                | previous coupling period is transferred
=============== ====================================================================

