Equation of State
=================

**Related CPP options:**

============= ==========================================================================
SALINITY      Activate salinity as an active tracer
NONLIN_EOS    Activate nonlinear equation of state
SPLIT_EOS     | Activate the split of the nonlinear equation of state in adiabatic 
              | and compressible parts for reduction of pressure gradient errors
============= ==========================================================================

*Preselected options:*
::

# define SALINITY 
# define NONLIN_EOS 
# define SPLIT_EOS

The density is obtained from temperature and salinity (if SALINITY defined) 
via a choice of linear :math:`\rho(T)` or nonlinear :math:`\rho(T,S,P)` equation 
of state (EOS) described in :cite:t:`shchepetkin_method_2003`. The nonlinear EOS 
corresponds to the UNESCO formulation as derived by :cite:t:`jackett_minimal_1995` 
that computes in situ density as a function of potential temperature, salinity and 
pressure. 

To reduce errors of pressure-gradient scheme associated with nonlinearity of 
compressibility effects, :cite:t:`shchepetkin_method_2003` introduced a Taylor expansion of 
this EOS that splits it into an adiabatic and a linearized compressible part (SPLIT_EOS):

.. math::

  \rho = \rho_0 + \rho_1(T,S) + q_1(T,S) \ |z|


where :math:`\rho_1(T,S)` is the sea-water density perturbation at the standard pressure 
of 1 Atm (sea surface), :math:`q_1` is the compressibility coefficient, and :math:`|z|` is 
absolute depth, i.e. the distance from free-surface to the point at which density is computed. 
This splitting of the EOS into two separate contributions allows for the representation of 
spatial derivatives of density as the sum of adiabatic derivatives and the compressible part. 
This makes it straightforward to remove pressure effects so as to reduce pressure gradient 
errors, compute neutral directions, enforce stable stratification, compute Brunt-Väisäla 
frequency etc. 

The Brunt-Väisäla frequency :math:`N` (at horizontal :math:`\rho` and vertical :math:`w` points) 
is defined by:

.. math::
   N^2 = - \frac{g}{\rho_0} \frac{\partial \rho_{\theta}}{\partial z}


where :math:`\rho_{\theta}` is potential density, .i.e., the density that a parcel would acquire 
if adiabatically brought to depth :math:`z_w`.
