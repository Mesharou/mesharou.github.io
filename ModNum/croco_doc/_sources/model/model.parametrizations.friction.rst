
Bottom friction
###############

**Related CPP options:**

=============== =================================================
LIMIT_BSTRESS   Bottom stress limitation forstability
BSTRESS_FAST    Bottom stress computed in step3d_fast
BBL             Bottom boundary layer parametrization
=============== =================================================

**Specification in croco.nml:**

::


  &croco_bottom_drag
    rdrg = 3.0d-04
    rdrg2 = 0.d-3
    Zobt = 0.d-3
    Cdb_min = 1.d-4
    Cdb_max = 1.d-1
  /


* General form for 3D equations (cf get_vbc.F) :
 
  * If :math:`z_{0,b} \ne 0 \; \rightarrow` quadratic friction with log-layer (:math:`C_{d,\min} \le C_d \le C_{d,\max}`)

     .. math::

      \boldsymbol{\tau}_b = C_d \| \mathbf{u}_{k=1} \| \mathbf{u}_{k=1}, \qquad C_d = \left( \frac{ \kappa }{ \ln \left( [z_{1} - H] / z_{0,b}] \right)} \right)^2

  * If :math:`r_{\rm drg2} > 0 \; \rightarrow` quadratic friction with  :math:`C_d` = constant}

     .. math::

      \boldsymbol{\tau}_b = r_{\rm drg2} \| \mathbf{u}_{k=1} \| \mathbf{u}_{k=1}, 

  * Otherwise :math:`\; \rightarrow\;` linear friction

     .. math::

      \boldsymbol{\tau}_b = r_{\rm drg}  \mathbf{u}_{k=1}, 

* In the barotropic mode (cf step2D.F) :

  .. math::

    \qquad \boldsymbol{\tau}_{b}^{\rm 2d} = (r_{\rm drg} + r_{\rm drg2} \| \mathbf{\bar{u}} \|)  \mathbf{\bar{u}}


Documentation under construction for BSTRESS_FAST and BBL

BBL parametrization is detailed in the *Sediment and Biology models* section of the Doc (see :ref:`bbl`).   
