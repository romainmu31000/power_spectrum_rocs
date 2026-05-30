#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np


# In[2]:


# Compute deltarho/rho as a function of time.
# Input: rho -- density in pseudo-Lagrangian frame for each snapshot.
def get_deltarho_rho(rho):
    
    # Time averaged density.
    rho_tav = np.mean(rho, axis=0)
    
    deltarho_rho = np.empty(rho.shape, dtype=float)
    # Compute the ratio between density fluctuation and equilibrium density
    # (dimensionless quantity). ii span snapshot.
    for ii in range(np.shape(rho)[0]): 
        deltarho_rho[ii,:] = np.divide(rho[ii,:], rho_tav) - 1.0
    
    return deltarho_rho


# In pseudo-Lagrangian frame,
# 
# $\frac{\delta\rho}{\rho_0} = \frac{\rho (t) - \langle \rho (t) \rangle_t}{\langle \rho (t) \rangle_t}
# = \frac{\rho (t)}{\langle \rho (t) \rangle_t} - 1$

# In[ ]:




