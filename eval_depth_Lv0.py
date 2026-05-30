#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import matplotlib.pyplot as plt
from scipy import interpolate
from scipy.integrate import cumtrapz


# In[2]:


# Input quantities should have the same unit.
def eval_depth(logrho, logP, logT, Teff: float, logg: float, plot=False):
    
    # Culmulative integration inward. Inital value is set as 0 for now.
    # Convert g from cgs to simulation unit
    ym = cumtrapz(1.0 / 10.0**(logrho + logg), x=10.0**logP, initial=0.0)
    
    # Index where temperature close to Teff
    ind_near_surf = int( np.argmin(np.abs(10.0**logT - Teff)) )
    
    # Function y(T)
    func_y_T = interpolate.Akima1DInterpolator(    x=10.0**logT[ind_near_surf-10:ind_near_surf+10], y=ym[ind_near_surf-10:ind_near_surf+10])
    # Evaluate y at Teff
    ym_surf = func_y_T(Teff)
    
    # Shift geometric depth such that y=0 corresponds to T=Teff
    ym = ym - ym_surf
    
    # Check
    if plot:
        plt.title(r'$T_{\rm eff} =$' + "{:7.2f}".format(Teff) +         r', $\log g = $' + "{:5.3f}".format(logg + 4.0), fontsize=11)
        plt.plot(ym[ind_near_surf-10:ind_near_surf+10],         10.0**logT[ind_near_surf-10:ind_near_surf+10], 'k-o', markersize=3)
        plt.axvline(x=0, color='grey', linestyle='dotted', linewidth=1)
        plt.axhline(y=Teff, color='grey', linestyle='dotted', linewidth=1)
        plt.xlabel('Geometric depth')
        plt.ylabel(r'$T$')
        plt.show()
        plt.close()
    #end if
    
    return ym


# # Evaluate geomertic depth for the interpolated structure from the hydrostatic equation
# \begin{equation}
# y_0 = \int_{P_{\min}}^{P_0} \frac{1}{\rho g} \; dP,
# \end{equation}
# where $P$ is total pressure and $y$ is geometric depth.

# In[ ]:




