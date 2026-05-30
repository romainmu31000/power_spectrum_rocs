#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import glo_phys_const_Lv0, get_PS_Lv0


# In[2]:


# Compute power spectrum of parts per million. 
# Need Effective temperature of each snapshot.
def get_PS_ppm(Teff_path: str, ppm_amplitude: bool):
    
    glo_phys_const_Lv0.glo_phys_const()
    
    # Effective temperature in each snapshot.
    arr_Teff = np.loadtxt(Teff_path)
    num_ss = len(arr_Teff)
    
    # Total flux in cgs unit.
    arr_Ftot = glo_phys_const_Lv0.SB_CONST * arr_Teff**4
    mean_Ftot = np.mean(arr_Ftot)

    # Parts per million = (F_tot/<F_tot> - 1)*10^6 = deltaF/<F_tot> * 10^6
    arr_ppm = (arr_Ftot / mean_Ftot - 1.0) * 1e6
    
    # ppm power spectrum.
    PS_ppm = get_PS_Lv0.get_PS(arr_x=arr_ppm, amplitude=ppm_amplitude)
    
    return PS_ppm


# In[ ]:




