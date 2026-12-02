:gitlab_url: https://gitlab.inria.fr/croco-ocean/croco_doc


.. croco doc documentation master file, created by
   sphinx-quickstart on Fri Apr 12 11:55:47 2019.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

***********************************
CROCO'S Documentation         |foo|
***********************************


CROCO is an oceanic modeling system built upon ROMS_AGRIF and maintained 
by IRD, INRIA, CNRS, IFREMER and SHOM, French institutes working on 
environmental sciences and applied mathematics. An important objective 
for CROCO is to resolve very fine scales (especially in the coastal area), 
and their interactions with larger scales. It includes new capabilities 
such as a non-hydrostatic solver, ocean-wave-atmosphere coupling, evolving 
sediment dynamics and marine biogeochemistry, new high-order numerical 
schemes for advection and mixing, and a dedicated I/O server (XIOS). 
Toolboxes for pre- and post-processing, CROCO_TOOLS and CROCO_PYTOOLS, accompany the 
source code. CROCO will keep evolving and integrating new capabilities 
in the following years.


.. toctree::
   :maxdepth: 3

   model.rst

.. toctree::
   :maxdepth: 3
   
   tutos.rst

.. toctree::

   ref.rst



.. |foo| image:: _static/croco_index.jpg
         :scale: 15 %
