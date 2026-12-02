Time Stepping
=============

CROCO is discretized in time using a third-order predictor-corrector scheme (referred to as LFAM3)
for tracers and baroclinic momentum. It is a split-explicit, free-surface ocean model, where short 
time steps are used to advance the surface elevation and barotropic momentum, with a much larger time 
step used for tracers, and baroclinic momentum. The model has a 2-way time-averaging procedure for the 
barotropic mode, which satisfies the 3D continuity equation. The specially designed 3rd order predictor-corrector time 
step algorithm is described in :cite:t:`shchepetkin_regional_2005` and is summarized in this subsection.

.. figure:: figures/timestepping.png
   :scale: 37 %
   :align: center
   
   Fig: schematic view of the Croco predictor-corrector hydrostatic kernel 

**General structure of the time-stepping:**

::

   call prestep3D_thread()    ! Predictor step for 3D momentum and tracers
   call step2d_thread()       ! Barotropic mode
   call step3D_uv_thread()   ! Corrector step for momentum
   call step3D_t_thread()    ! Corrector step for tracers


3D momentum and tracers 
-----------------------

Predictor-corrector approach : **Leapfrog (LF) predictor with 3rd-order Adams-Moulton (AM) interpolation (LFAM3 timestepping)**.
This scheme is used to integrate 3D advection, the pressure gradient term, the continuity equation and the Coriolis term 
which are all contained in the :math:`{\rm RHS}` operator (the time tendencies). 

.. figure:: figures/timestepping_3Dequations.png
   :scale: 30 %
   :align: center

For a given quantity :math:`q` with :math:`q_t = {\rm RHS}(q)` we can write

.. math::
   \left\{
   \begin{array}{rcll}
   \displaystyle q^{n+1,\star} & = & \displaystyle q^{n-1} + 2 \varDelta t \; {\rm RHS} \left\{ q^n  \right\} & \qquad \qquad  {\rm (LF)}\\
   \displaystyle q^{n+\frac{1}{2}} & = & \displaystyle \frac{5}{12} \; q^{n+1,\star} + \frac{2}{3} \; q^n - \frac{1}{12} \; q^{n-1} & \qquad \qquad  {\rm (AM3)} \\
   \displaystyle q^{n+1} & = & \displaystyle q^n + \varDelta t \; {\rm RHS} \left\{ q^{n+\frac{1}{2}}  \right\}& \qquad \qquad  {\rm (corrector)}\\
   \end{array}
   \right.

which can be rewritten in a compact way as used in the Croco code : 

.. math::
   :nowrap:

   \begin{eqnarray*}
   q^{n+\frac{1}{2}} & = & \left( \frac{1}{2} - \gamma \right) q^{n-1} +  \left( \frac{1}{2} + \gamma \right) q^{n} + (1 - \gamma)\varDelta t \; {\rm RHS} \left\{ q^n  \right\}  \\ 
   q^{n+1} & = &  q^n + \varDelta t \; {\rm RHS} \left\{ q^{n+\frac{1}{2}}  \right\} 
   \end{eqnarray*}

with :math:`\gamma = \frac{1}{6}`.

Physical parameterizations for vertical mixing, rotated diffusion and viscous/diffusion terms 
are computed once per time-step using an Euler step.


Tracers-momentum coupling 
-------------------------

.. figure:: figures/timestepping_veltra_cpl.png
   :scale: 30 %
   :align: center

The numerical integration of internal waves can be studied using the following subsystem of equations

.. math::
   \left\{
   \begin{array}{rcl}
   \displaystyle \partial_z w + \partial_x u &=& 0  \\ 
   \displaystyle \partial_z p + \rho g &=& 0  \\ 
   \displaystyle \partial_t u + \frac{1}{\rho_0} \partial_x p &=& 0 \\ 
   \displaystyle \partial_t \rho + \partial_z (w \rho) &=& 0
   \end{array}
   \right.

Predictor step:

.. math::
   :nowrap:

   \begin{eqnarray*}
   \partial_x p^n = g \; \partial_x \left( \int_{z}^0  \rho^n dz \right)  & \qquad \rightarrow \qquad &  u^{n+\frac{1}{2}} = \left( \frac{1}{2} - \gamma \right) u^{n-1} +  \left( \frac{1}{2} + \gamma \right) u^{n} + (1 - \gamma) \frac{\Delta t}{\rho_0} \;   (\partial_x p^{n}) \\
   w^n = - \int_{-H}^{z} \partial_x  u^n dz'  &\qquad \rightarrow \qquad& \rho^{n+\frac{1}{2}} = \left( \frac{1}{2} - \gamma \right) \rho^{n-1} +  \left( \frac{1}{2} + \gamma \right) \rho^{n} + (1 - \gamma) \Delta t\;   \partial_z (w^{n} \rho^{n})
   \end{eqnarray*}

Corrector step:

.. math::
   :nowrap:

   \begin{eqnarray*}
   \partial_x p^{n+\frac{1}{2}} = g \; \partial_x \left( \int_{z}^0  \rho^{n+\frac{1}{2}} dz \right)  & \qquad \rightarrow \qquad & u^{n+1} = u^{n} + \frac{\Delta t}{\rho_0} \;   (\partial_x p^{n+\frac{1}{2}}) \\
   w^{n+\frac{1}{2}} = - \int_{-H}^{z} \partial_x  \left\{  \frac{3 u^{n+\frac{1}{2}}}{4}  + \frac{u^n + u^{n+1}}{8}   \right\} dz'  & \qquad \rightarrow \qquad & \rho^{n+1} = \rho^{n} + \Delta t\;   \partial_z (w^{n+\frac{1}{2}} \rho^{n+\frac{1}{2}})
   \end{eqnarray*}

Consequences:

* 3D-momentum integrated before the tracers in the corrector
* 2 evaluations of the pressure gradient per time-step 
* 3 evaluations of the continuity equation per time-step

Barotropic mode 
---------------

.. figure:: figures/timestepping_barotropic.png
   :scale: 30 %
   :align: center

**Generalized forward-backward (predictor-corrector)**

1. AB3-type extrapolation

.. math::
   :nowrap:

   \begin{eqnarray*}
   D^{m+\frac{1}{2}} &=& H + \left( \frac{3}{2} + \beta  \right) \zeta^{m} -  \left( \frac{1}{2} + 2\beta  \right) \zeta^{m-1} + \beta \zeta^{m-2} \\
   \overline{u}^{m+\frac{1}{2}} &=& \left( \frac{3}{2} + \beta  \right) \overline{u}^{m} -  \left( \frac{1}{2} + 2\beta  \right) \overline{u}^{m-1} + \beta \overline{u}^{m-2} 
   \end{eqnarray*}

2. Integration of :math:`\zeta`

.. math::
   \zeta^{m+1} = \zeta^{m} - \Delta \tau \; \partial_x( D^{m+\frac{1}{2}} \overline{u}^{m+\frac{1}{2}} )

3. AM4 interpolation

.. math::
   \zeta^{\star} =  \left(\frac{1}{2}+\gamma+2\varepsilon\right) \zeta^{m+1} + \left(\frac{1}{2}-2\gamma-3\varepsilon\right) \zeta^{m} + \gamma \zeta^{m-1} + \varepsilon \zeta^{m-2}

4. Integration of :math:`\bar{u}`

.. math::
   \overline{u}^{m+1} = \frac{1}{D^{m+1}} \left[  D^{m} \overline{u}^{m} + \Delta \tau \; {\rm RHS2D}(D^{m+\frac{1}{2}}, \overline{u}^{m+\frac{1}{2}}, \zeta^{\star}) \right]

where the parameter values are :math:`(\beta,\gamma,\varepsilon)=(0.281105,0.088,0.013)` except when the filter\_none option is activated (see below).



Baroclinic-barotropic coupling 
------------------------------

.. figure:: figures/timestepping_baro_cpl.png
   :scale: 30 %
   :align: center

Slow forcing term of the barotrope by the barocline is extrapolated

.. math::
   {\cal F}_{3D}^{n+\frac{1}{2}} = \left\{ \int {\rm rhs}(u,v) dz - {\rm rhs2D}(\bar{u},\bar{v}) \right\}^{n+\frac{1}{2}} = {\rm Extrap}(  {\cal F}_{3D}^{n}, {\cal F}_{3D}^{n-1}, {\cal F}_{3D}^{n-2})

M2\_FILTER\_POWER option
^^^^^^^^^^^^^^^^^^^^^^^^

Barotropic integration from :math:`n` to :math:`n+M^{*} \Delta \tau`  (:math:`M^{*} \le 1.5 M`)

.. figure:: figures/Shortstep.png
   :scale: 50 %
   :align: center

Because of predictor-corrector integration two barotropic filters are needed

* :math:`\left< \zeta \right>^{n+1} \rightarrow \;` update of the vertical grid 
* :math:`\left< U \right>^{n+1} \rightarrow \;` correction of baroclinic velocities at time :math:`n+1` 
* :math:`\left<\left< U \right>\right>^{n+\frac{1}{2}} \rightarrow \;` correction of baroclinic velocities at time :math:`n+\frac{1}{2}` 

.. figure:: figures/filters.png
   :scale: 50 %
   :align: center

M2\_FILTER\_NONE option
^^^^^^^^^^^^^^^^^^^^^^^

**Motivation:** averaging filters can lead to excessive dissipation in the barotropic mode

**Objective:** put the minimum amount of dissipation to stabilize the splitting

Diffusion is introduced within the barotropic time-stepping rather than averaging filters 
by adapting the parameters in the generalized forward-backward scheme 

.. math::
   (\beta,\gamma,\varepsilon)=(0.281105,0.08344500 - 0.51358400 \alpha_{\rm d},0.00976186 - 0.13451357 \alpha_{\rm d})

with :math:`\alpha_{\rm d} \approx 0.5`.

Remarks: 

* This option may require to increase :math:`{\rm NDTFAST} = \varDelta t_{\rm 3D} /  \varDelta t_{\rm 2D}` 
  because the stability constraint of the modified generalized forward-backward scheme is less than the one 
  of the original generalized forward-backward scheme. 
* The filter\_none approach is systematically more efficient than averaging filters

Stability constraints 
---------------------

* **Barotropic mode** (note that considering an Arakawa C-grid divides the theoretical stability limit by a factor of 2)

.. math::
   \Delta t \sqrt{ g H \left( \frac{1}{\Delta x^2} + \frac{1}{\Delta y^2} \right) } \le 0.89


* **3D advection** 

.. math::
   \alpha_{\rm adv}^x + \alpha_{\rm adv}^y + \beta \alpha_{\rm adv}^z \le \alpha^\star_{\rm horiz}

where :math:`\alpha_{\rm adv}^x`, :math:`\alpha_{\rm adv}^y`, and :math:`\alpha_{\rm adv}^z` are the Courant numbers in each direction 
and :math:`\beta = \alpha^\star_{\rm horiz} / \alpha^\star_{\rm vert}` a coefficient arising from the fact that different advection schemes with different stability criteria may be used in the horizontal and vertical directions. 
Typical CFL values for :math:`\alpha^\star_{\rm horiz}` and :math:`\alpha^\star_{\rm vert}` with Croco time-stepping algorithm are 

.. table:: 
   :align: center

   ================ ================
   Advection scheme Max Courant number (:math:`\alpha^\star`)
   ================ ================
   C2                      1.587
   UP3                     0.871
   SPLINES                 0.916
   C4                      1.15
   UP5                     0.89
   C6                      1.00 
   ================ ================




* **Internal waves**

.. math::
   \Delta t c_1 \sqrt{\frac{1}{\Delta x^2} + \frac{1}{\Delta y^2}  } \le 0.843686

where :math:`c_1` the phase speed associated with the first (fastest) baroclinic mode. 
 
* **Coriolis**

.. math::
   f \Delta t \le 1.58




