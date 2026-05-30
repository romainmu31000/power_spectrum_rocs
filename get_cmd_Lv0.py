
# coding: utf-8

# In[1]:

#!/usr/bin/env ipython


# In[2]:

import numpy as np


# In[3]:

# cmd = column mass density
# Input:
# 1. 1D vertical density profile (can be horizontally averaged density)
# or 3D density datacube.
# 2. Geometric depth.
def get_cmd(rho: np.array, ym: np.array):
    # Initialize.
    cmd = np.empty(rho.shape, dtype=float)
    
    if len(rho.shape)==1:
        # Check: 1D density must have the same shape as mesh ym.
        if rho.shape!=ym.shape:
            print("Error: 1D density and mesh ym does not have the same shape!")
            return
    
        # Calculate the initial value of column mass density.
        cmd[0] = 0.5 * np.abs(ym[1] - ym[0]) * rho[0]
        # Calculate the column mass density.
        # Trapezoid rule for integration is applied here.
        # Same method was used in Magic's IDL routine, see 'tau_calc.pro', 
        # and these two codes give almost the same result.
        for ii in range(1,len(ym)):
            dy = np.abs(ym[ii] - ym[ii-1])
            cmd[ii] = cmd[ii-1] + (0.5 * np.abs(rho[ii-1] + rho[ii]) * dy)
        
    elif len(rho.shape)==3:
         # Ensure that the vertical component of rho have the same shape as ym.
        if (np.shape(rho)[1]!=np.shape(ym)[0]):
            print('''Error: the vertical component of rho 
            must have the same shape as mesh ym!''')
            return
        
        cmd[:,0,:] = 0.5 * np.abs(ym[1] - ym[0]) * rho[:,0,:]
        for ii in range(1,len(ym)):
            dy = np.abs(ym[ii] - ym[ii-1])
            cmd[:,ii,:] = cmd[:,ii-1,:] + (0.5 * np.abs(rho[:,ii-1,:] + rho[:,ii,:]) * dy)
        
    else:
        print('Error: rho can only be 1D or 3D array!')
        return
    
    return cmd


# In[ ]:



