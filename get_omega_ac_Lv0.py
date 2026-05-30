#!/usr/bin/env python
# coding: utf-8

# In[1]:


import sys
import numpy as np


# In[2]:


# Calculate acoustic cut-off frequency omega_ac in first order or 
# according to Eq.7.89 of JCD lecture.
# Input: horizontal- and time-averaged 3D data.
def get_omega_ac_1D(dic_av_3D: dict, first_order=True):
    
    # Averaged density, sound speed in simulation unit.
    rho = dic_av_3D['rho']
    ym = dic_av_3D['ym']
    cs = dic_av_3D['cs']
    
    # Density scale height.
    Hrho = 1.0 / np.gradient(np.log(rho), ym)
    
    # Angular frequency in simulation unit.
    omega_ac = cs / (2.0*Hrho)
    
    # Acoustic cut-off (angular) frequency as defined in Eq.7.89 of JCD lecture.
    if (not first_order): omega_ac = omega_ac * np.sqrt(1.0 + 2.0*np.gradient(Hrho, ym))
    
    return omega_ac


# In[3]:


# Input: horizontal-averaged data -- have vertical and time dimensions.
def get_omega_ac_2D(dic_av_3D: dict, first_order=True):
    
    # Check array shape
    if (dic_av_3D['ym'].ndim==1):
        dim_ok = (len(dic_av_3D['ym'])==dic_av_3D['rho'].shape[1])
    elif (dic_av_3D['ym'].ndim==2):
        dim_ok = (dic_av_3D['ym'].shape==dic_av_3D['rho'].shape)
    #end if
    
    if not dim_ok: sys.exit('Error: 2D data array is inconsistent with vertical mesh.')
    
    # Density scale height.
    Hrho = 1.0 / np.gradient(np.log(dic_av_3D['rho']), dic_av_3D['ym'], axis=1)
    
    # Angular frequency in simulation unit.
    omega_ac = dic_av_3D['cs'] / (2.0*Hrho)
    
    # Acoustic cut-off (angular) frequency as defined in Eq.7.89 of JCD lecture.
    if (not first_order): omega_ac = omega_ac *     np.sqrt(1.0 + 2.0*np.gradient(Hrho, dic_av_3D['ym'], axis=1))
    
    return omega_ac


# # Acoustic cut-off frequency $\omega_{\rm ac}$
# \begin{equation}
# \omega_{\rm ac} = \frac{c_s}{2H_{\rho}} \sqrt{ 1 - 2\frac{dH_{\rho}}{dr} },
# \end{equation}
# where 
# \begin{equation}
# H_{\rho} = - \left( \frac{d\ln\rho}{dr} \right)^{-1},
# \end{equation}
# is the density scale height.
# ## First order approximation: 
# \begin{equation}
# \omega_{\rm ac} = \frac{c_s}{2H_{\rho}}
# \end{equation}

# In[ ]:




