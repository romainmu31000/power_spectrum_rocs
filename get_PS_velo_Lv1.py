#!/usr/bin/env python
# coding: utf-8

# In[1]:


import sys
import numpy as np
from scipy import interpolate
import get_PS_Lv0


# In[2]:


# Evaluate the power spectrum of rms vertical velocity or 
# vertical velocity amplitude at given location.
# Input: 1. vy -- averaged vertical velocity in each snapshot.
# 2. coord -- coordinate info. Can be geometric depth or (log) optical depth.
# 3. choice -- 'ym' or 'logtau'
# 4. velocity_amplitude -- output velocity amplitude or rms velocity?
# 5. location -- the geometric depth (ym) or log10 optical depth where
# the final power spectrum is evaluated. If not defined (None), 
# the output will be an 2D array containing PS at every vertical layer.
def get_PS_velo(vy, coord, choice: str, velocity_amplitude: bool, location=None):
    
    # Snapshot number.
    num_ss = np.shape(vy)[0]
    # Number of vertical grid point.
    num_grid = np.shape(vy)[1]
    
    # Check
    if (len(coord)!=num_grid): sys.exit('Error: the size of vy and coord is not consistent.')
    
    # Calculate velocity power spectrum for each depth. 
    # Note: The discrete Fourier transform does not depend on any dimensional parameter.
    # The input vertical velocity is regarded as a coefficient.
    PS_vy = np.empty(vy.shape, dtype=float)
    # jj span verticle grid point.
    for jj in range(num_grid): PS_vy[:,jj] = get_PS_Lv0.get_PS(    arr_x=vy[:,jj], amplitude=velocity_amplitude)  
    
    if location is None:
        return PS_vy
    
    else:
        # This array contains the power spectrum of surface (r=R_phot) vertical velocity.
        one_PSvy = np.empty(num_ss, dtype=float)
        for kk in range(num_ss):
            if coord[1] > coord[0]:
                func_x_PSvy = interpolate.splrep(coord, PS_vy[kk,:], k=1, s=0)
            else:
                func_x_PSvy = interpolate.splrep(coord[::-1], PS_vy[kk,::-1], k=1, s=0)
            #end if
        
            # Evaluate F[u_y]^2 at a particular location.
            one_PSvy[kk] = interpolate.splev(location, func_x_PSvy, der=0)
        #end for
        
        return one_PSvy


# In[ ]:




