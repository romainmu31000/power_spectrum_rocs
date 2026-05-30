#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np


# In[2]:


# Calculate optical depth in 3D with given absorption coefficient 
# and geometric depth.
def calc_tau_3D(alpha: np.ndarray, ym: np.ndarray, taumin: np.ndarray):
    
    num_ny = len(ym)
    
    # Check arrays.
    if (alpha.shape[1]!=num_ny):
        print('Error: Inconsistent size between alpha and ym.')
        return
    
    if (taumin.shape[0]!=alpha.shape[0]) or (taumin.shape[1]!=alpha.shape[2]):
        print("Error: array taumin doesn't have the right shape.")
        return

    #------------------------------Calculate tau------------------------------#
    arr_tau = np.empty(alpha.shape, dtype=float)
    arr_dtau = np.empty(alpha.shape, dtype=float)
    # Set initial condition: dtau_0 = 0.5 * (0+alpha(y_0)) * (y_1 - y_0)
    # and taumin are the initial values of tau.
    arr_dtau[:,0,:] = 0.5 * alpha[:,0,:] * (ym[1] - ym[0])
    arr_tau[:,0,:]  = taumin + arr_dtau[:,0,:]
    
    for jj in range(1,num_ny):
        # Integrate along vertical direction using the trapezoid rule.
        # dtau_i = (1/2) * (alpha(y_i-1) + alpha(y_i)) * (y_i - y_i-1)
        dy = ym[jj] - ym[jj-1]
        arr_dtau[:,jj,:] = 0.5 * (alpha[:,jj-1,:] + alpha[:,jj,:]) * dy
        arr_tau[:,jj,:] = arr_tau[:,jj-1,:] + arr_dtau[:,jj,:]

    return arr_tau


# In[3]:


# Calculate optical depth in 1D.
# Input: 1. alpha -- extinction coefficient
# 2. ym -- geometric depth
# 3. tau1 (optional) -- the first tau value, compute it if not set.
# 4. taumin (optional) -- the base value for calculating tau1.
def calc_tau_1D(alpha: np.ndarray, ym: np.ndarray, tau1=None, taumin=0.0):
    
    # Check arrays.
    if (alpha.shape!=ym.shape):
        print('Error: Inconsistent size between alpha and ym.')
        return
    #end if
    
    num_ny = len(ym)
    
    #------------------------------Calculate tau------------------------------#
    arr_tau = np.empty(num_ny, dtype=float)
    arr_dtau = np.empty(num_ny, dtype=float)
    
    # Calculate the first tau value if necessary.
    if tau1 is None:
        # Set initial condition: dtau_0 = 0.5 * (0+alpha(y_0)) * (y_1 - y_0)
        # and taumin are the initial values of tau.
        arr_dtau[0] = 0.5 * alpha[0] * (ym[1] - ym[0])
        arr_tau[0]  = taumin + arr_dtau[0]
    else:
        arr_dtau[0] = tau1
        arr_tau[0]  = tau1
    #end if
    
    for jj in range(1,num_ny):
        # Integrate along vertical direction using the trapezoid rule.
        # dtau_i = (1/2) * (alpha(y_i-1) + alpha(y_i)) * (y_i - y_i-1)
        dy = ym[jj] - ym[jj-1]
        arr_dtau[jj] = 0.5 * (alpha[jj-1] + alpha[jj]) * dy
        arr_tau[jj] = arr_tau[jj-1] + arr_dtau[jj]
    #end for
    
    return arr_tau


# In[ ]:




