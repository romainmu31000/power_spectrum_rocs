
# coding: utf-8

# In[1]:

#!/usr/bin/env ipython


# In[2]:

import numpy as np


# In[3]:

# Translated from IDL routine derivs.pro, calculate first order derivative
# as in the Stagger-code.
# f can only be 1D or 3D array for now, and x must be 1D array.
def derivs(f, x):
    # Initialize.
    num_siz = int(x.shape[0])
    dfdx = np.zeros(f.shape, dtype=float)
    dfdx_dn = np.zeros(f.shape, dtype=float)
    dfdx_up = np.zeros(f.shape, dtype=float)
    
    if len(f.shape)==1:
        # Ensure that f and x have the same shape
        if f.shape!=x.shape:
            print("Error: 1D array f and x must have same shape!")
            return
    
        for ii in range(1,num_siz-1):
            # df/dx at i-1/2
            dfdx_dn[ii] = (f[ii] - f[ii-1]) / (x[ii] - x[ii-1])
            # df/dx at i+1/2
            dfdx_up[ii] = (f[ii+1] - f[ii]) / (x[ii+1] - x[ii])
            # df/dx at i
            dfdx[ii] = ( (x[ii+1] - x[ii]) * dfdx_dn[ii] +             (x[ii] - x[ii-1]) * dfdx_up[ii] ) / (x[ii+1] - x[ii-1])
    
        # Left and right boundary, linear extrapolation.
        dfdx[0] = 2.0*dfdx_dn[1] - dfdx[1]
        dfdx[-1] = 2.0*dfdx_up[-2] - dfdx[-2]
    
    elif len(f.shape)==3:
        # Ensure that the vertical component of f have the same shape as x.
        if (np.shape(f)[1]!=np.shape(x)[0]):
            print("Error: the vertical component of f must have the same shape as x!")
            return
        
        for ii in range(1,num_siz-1):
            # df/dx at i-1/2
            dfdx_dn[:,ii,:] = (f[:,ii,:] - f[:,ii-1,:]) / (x[ii] - x[ii-1])
            # df/dx at i+1/2
            dfdx_up[:,ii,:] = (f[:,ii+1,:] - f[:,ii,:]) / (x[ii+1] - x[ii])
            # df/dx at i
            dfdx[:,ii,:] = ( (x[ii+1] - x[ii]) * dfdx_dn[:,ii,:] +             (x[ii] - x[ii-1]) * dfdx_up[:,ii,:] ) / (x[ii+1] - x[ii-1])
    
        # Left and right boundary, linear extrapolation.
        dfdx[:,0,:] = 2.0*dfdx_dn[:,1,:] - dfdx[:,1,:]
        dfdx[:,-1,:] = 2.0*dfdx_up[:,-2,:] - dfdx[:,-2,:]
        
    else:
        print('Error: f can only be 1D or 3D array!')
        return
        
    return dfdx


# In[ ]:



