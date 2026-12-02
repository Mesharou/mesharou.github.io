.. _wavemaker:

Wavemaker
=========

WAVE_MAKER is useful for wave-resolving simulations in the nearshore zone. 
In wave-resolving nearshore problem, a spectrum of linear waves can be forced at 
the offshore boundary via an analytical wavemaker (parameters set in ``croco.nml`` and 
used in wave_maker.h as part of the ana_bry subroutine). The spectrum is based by 
default on a JONSWAP statistical distribution and has frequency and directional spreading. 

A single-sum wavemaker (i.e. each component of the wave has a distinct frequency 
and direction) is implemented in CROCO to alleviate the problem of coherent wave 
interference arising from double-summation methods (:cite:t:`treillou_wavemaker_2024`). 
A single-sum wavemaker solves this problem and is also much more cost-effective 
(and does not require high-frequency resolution).

Formulation
-----------

The offshore wavemaker is used with OBC_WEST or OBC_EAST, providing BRY array values 
for free surface elevation :math:`\eta`, cross-shore and alongshore 
velocities :math:`(u,v)`, according to the following equations:

.. math::

  \eta_{bc}(y,t)=\sum_i^{N\times M} a_i \cos(k_{y,i}y - \omega_i t - \phi_{i})

  u_{bc}(x,y,t)=\eta_{bc}(y,t) \omega_p \cos(\theta_m) \frac{\cosh(k_p(z+h))}{\sinh(k_p h)}

  v_{bc}(x,y,t)=\eta_{bc}(y,t) \omega_p \sin(\theta_m) \frac{\cosh(k_p(z+h))}{\sinh(k_p h)}

with :

* :math:`a_i = a_m \sqrt{\frac{D(\theta_i) S(\omega_i) d\omega}{\sum_i D(\theta_i) S(\omega_i) d\omega}}` : 
  amplitude given by the statistical distribution 
  :math:`S(\omega_i,\theta_i)=S(\omega_i) \times D(\theta_i)`, the product of a 
  JONSWAP frequency spectrum :math:`S(\omega_i)` and a Gaussian-type directional 
  spectrum :math:`D(\theta_i)`. :math:`i` is the index of spectral distribution in 
  frequency and direction; N and M are the number of frequencies and directions; 
  and :math:`d\omega` is frequency resolution.

* :math:`a_m=\sqrt{H_s/8}` is the rms wave amplitude (related to significant wave 
  height :math:`H_s`).

* :math:`\theta_i, \theta_m, \sigma_{\theta}` : i-th wave direction, mean wave 
  direction, and directional spread around the mean. 

* :math:`k_{y,i}=k_i \text{sin}(\theta_i )` : alongshore wavenumber (:math:`k_i` 
  being the linear theory wavenumber given by :math:`\omega_i^2 = g k_i \text{tanh}(k_i h)` 
  with :math:`h` the mean water depth)

* :math:`\omega_p, k_p` : peak frequency and wavenumber, 

* :math:`\phi_i` uniformly distributed random phase. 


Input parameters
----------------

Input parameters for the wavemaker are set in **croco.nml** under keyword: wave_maker 
(e.g., :ref:`flashrip` test case):

::

    &croco_wave_maker
        ! CPP: WAVE_MAKER
        ! RMS wave amplitude [m].
        wmaker_amp = 0.24
        ! Peak wave period [s].
        wmaker_prd = 13.0
        ! Mean wave direction [degrees].
        wmaker_dir = 0.0
        ! Directional spread [degrees].
        wmaker_dsp = 30.0
        ! Frequency spread – gamma parameter in the JONSWAP spectrum.
        wmaker_fsp = 3.3
        ! First frequency [Hz] (WAVE_MAKER_BICHROMATIC mode).
        wmaker_wf1 = 0.0
        ! Second frequency [Hz] (WAVE_MAKER_BICHROMATIC mode).
        wmaker_wf2 = 0.0
        ! Amplitude of the first bichromatic component [m].
        wmaker_wa1 = 0.0
        ! Amplitude of the second bichromatic component [m].
        wmaker_wa2 = 0.0
    /

``wmaker_amp``: wave amplitude 

``wmaker_prd``: peak period :math:`T_p = 2 \pi / \omega_p`

``wmaker_dir``: mean wave angle :math:`\theta_m`

``wmaker_dsp``: directional spread :math:`\sigma_{\theta}`

``wmaker_fsp``: peak enhancement factor :math:`\gamma` of JONSWAP spectrum

.. note:: 
    
    The directional spread is essential for generating short-crested waves 
    (and flash rips). The mean crest length should vary as 
    :math:`\lambda_p/(2 \sin{\sigma_{\theta}})`, with  :math:`\lambda_p=2 \pi / k_p` 
    the peak wavelength.

.. note:: 
    
    if WAVE_MAKER_SPECTRUM is not defined (see below), the wavemaker produces a 
    monochromatic wave.


**Related CPP options:**

=================== =================================================================
WAVE_MAKER            Activate Wavemaker for wave resolving nonhydrostatic case
WAVE_MAKER_SPECTRUM   Activate Wave spectrum with frequency spread (default: JONSWAP)
WAVE_MAKER_DSPREAD    Add directional spread in wave spectrum
WAVE_MAKER_OBLIQUE    Specify if Non-zero mean angle (compute v component)
=================== =================================================================

*Preselected options:*

::

#ifdef WAVE_MAKER
# if defined WAVE_MAKER_JONSWAP || defined WAVE_MAKER_GAUSSIAN
#  define WAVE_MAKER_SPECTRUM
# endif
# ifdef WAVE_MAKER_SPECTRUM
#  ifdef WAVE_MAKER_JONSWAP
#  elif defined WAVE_MAKER_GAUSSIAN
#  else
#   define WAVE_MAKER_JONSWAP /* default */
#  endif
# endif
# if defined WAVE_MAKER_DSPREAD && defined NS_PERIODIC
#  define WAVE_MAKER_DSPREAD_PER /* correct direction for periodicity */
# endif
# ifndef WAVE_MAKER_SPECTRUM
#  define STOKES_WAVES
# endif
#endif


JONSWAP spectrum
----------------

As previously said, the spectrum distribution is the product of a JONSWAP 
frequency spectrum :math:`S(\omega)` and a Gaussian-type directional 
spectrum :math:`D(\theta)` : :math:`S(\omega,\theta)=S(\omega) \times D(\theta)`. 

The JONSWAP spectrum is formulated in CROCO as follows:

.. math::

    S(\omega) = H_s^2 \beta_J \omega_p^4 \omega^{-5} \text{exp} [-1.25 \omega^{-4}\omega_p^4] \gamma^r

function of the significant wave height :math:`H_s`, peak wave frequency :math:`\omega_p`, peak 
enhancement factor :math:`\gamma`, and:

.. math::

    r = \exp{ \left [ -\frac{1}{2} \left ( \frac{\omega - \omega_p}{\sigma_{\omega} \omega_p} \right )^2 \right ]}

    \sigma_{\omega} =
      0.07, & \text{ if}\ \omega \leq \omega_p \\
      0.09, & \text{ if}\ \omega>\omega_p

    \beta_J = \frac{0.06238 (1.094 - 0.01915 \log{\gamma})}{0.23+0.0336\gamma - 0.185(1.9+\gamma)^{-1}}

The directional spectrum around the mean direction :math:`\theta_m`, with directional 
spread :math:`\sigma_{\theta}`, is:

.. math::

    D(\theta) = \exp{\left[-\left(\frac{\theta - \theta_m}{1.5 \sigma_{\theta}}\right)^2\right]}

with :math:`\int_{\theta_{min}}^{\theta_{max}} D(\theta) d\theta = 1` to ensure that 
the directional spread (:math:`\sigma_{\theta}`) around the mean wave angle does not 
affect wave energy.
