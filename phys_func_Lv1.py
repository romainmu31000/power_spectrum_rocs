#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import glo_phys_const_Lv0


# # Physical functions, all in cgs unit.

# In[2]:


glo_phys_const_Lv0.glo_phys_const()


# In[3]:


# Integrated Planck function
def integrate_planck(T):
    return (glo_phys_const_Lv0.SB_CONST/np.pi) * np.power(T,4)


# In[4]:


# Planck function
def planck(T, var, frequency: bool):
    
    if frequency:
        # B(T,nu)
        return (2.0*glo_phys_const_Lv0.H_PLANCK*var**3 / glo_phys_const_Lv0.C_LIGHT**2) /         (np.exp( (glo_phys_const_Lv0.H_PLANCK*var)/(glo_phys_const_Lv0.KB_CONST*T) ) - 1.0)
    else:
        # B(T,lambda)
        return (2.0*glo_phys_const_Lv0.H_PLANCK*glo_phys_const_Lv0.C_LIGHT**2 / var**5) /         (np.exp( (glo_phys_const_Lv0.H_PLANCK*glo_phys_const_Lv0.C_LIGHT) /         (var * glo_phys_const_Lv0.KB_CONST*T) ) - 1.0)


# In[ ]:




