#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np

# In[2]:


def get_deltaP_turb(dic_pLav_3D: dict):
    
    mat_ss_Pturb = dic_pLav_3D['Pturb']
    
    # Turbulent pressure fluctuation.
    tav_Pturb = np.mean(mat_ss_Pturb, axis=0)
    deltaP_turb = np.empty(mat_ss_Pturb.shape, dtype=float)
    # In pseudo-Lagrangian frame, deltaP = P_turb,L - <P_turb,L>_t. 
    # jj span snapshots.
    for jj in range(np.shape(mat_ss_Pturb)[0]): 
        deltaP_turb[jj,:] = mat_ss_Pturb[jj,:] - tav_Pturb
            
    return deltaP_turb


# In[3]:


def get_deltaP_ther(dic_pLav_3D: dict, mat_ss_P):
    
    # Pseudo-Lagrangian averaged 3D data.
    mat_ss_rho = dic_pLav_3D['rho']
    mat_ss_Gamma_ad = dic_pLav_3D['Gamma_ad']
    num_ss = np.shape(mat_ss_rho)[0]
    num_ny = np.shape(mat_ss_rho)[1]
    
    # The time average of pressure, density and gamma1.
    tav_P = np.mean(mat_ss_P, axis=0)
    tav_rho = np.mean(mat_ss_rho, axis=0)
    tav_Gamma = np.mean(mat_ss_Gamma_ad, axis=0)
    # Compute the non-adiabatic pressure fluctuation from SN01 Eq.3.
    deltaP_nad = np.empty([num_ss,num_ny], dtype=float)
    for ii in range(num_ss):
        deltaP_nad[ii,:] = (mat_ss_P[ii,:] -         (tav_Gamma*tav_P/tav_rho)*mat_ss_rho[ii,:]) - (1.0 - tav_Gamma) * tav_P
        
    return deltaP_nad


# In[4]:


# Compute non-adiabatic (total, thermal or turbulent) pressure fluctuation 
# as a function of time.
# Input: 1. dic_pLav_3D -- dictionary contains horizontal averaged data 
# in pseudo-Lagrangian frame.
# 2. pressure -- 'Ptot', 'Pther', 'Pturb' compute total/thermal/turbulent 
# non-adiabatic pressure fluctuation.
# 3. method -- specify which analytical formula used in the calculation, 
# 'SN01Eq3' or 'NSA09'.
def get_deltaP_nad(dic_pLav_3D: dict, pressure='Ptot', method=None):
    
    # Turbulent pressure fluctuation only.
    if pressure=='Pturb': 
        deltaP_nad = get_deltaP_turb(dic_pLav_3D=dic_pLav_3D)
    
    # Non-adiabatic thermal pressure fluctuation only, calculated via SN01 Eq.3.
    elif pressure=='Pther':
        deltaP_nad = get_deltaP_ther(dic_pLav_3D=dic_pLav_3D, mat_ss_P=dic_pLav_3D['Pther'])
    
    # Non-adiabatic total pressure fluctuation calculated via SN01 Eq.3.
    elif (pressure=='Ptot' and method=='SN01Eq3'):
        deltaP_nad = get_deltaP_ther(dic_pLav_3D=dic_pLav_3D, mat_ss_P=dic_pLav_3D['Ptot'])
    
    # Total non-adiabatic pressure fluctuation calculated via NSA09 Eq.51. 
    elif (pressure=='Ptot' and method=='NSA09'):
        deltaP_ther = get_deltaP_ther(dic_pLav_3D=dic_pLav_3D, mat_ss_P=dic_pLav_3D['Pther'])
        deltaP_turb = get_deltaP_turb(dic_pLav_3D=dic_pLav_3D)
        deltaP_nad = deltaP_ther + deltaP_turb
        
    else:
        print('Error: pressure is ' + pressure + ', method is ' + method +         '. This is wrong combination.')
        return
    
    return deltaP_nad


# In[ ]:




