#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
from scipy import interpolate


# In[2]:


# Map quantities from an old geometric depth scale to a new depth scale.
# Note: This script uses linear interpolation only.
# Input: 1. ym_ref -- new (reference) geometric depth.
# 2. ym -- old depth scale.
# 3. arr_f -- quantities corresponds to the old depth scale.
# Optional: 4. What to do if ym_ref goes beyond the range covered by ym?
# The default choice is constant extrapolation.
# Output: Quantities in new depth scale.
def map_depth(ym_ref, ym, arr_f, above='constant'):
    
    # Map f into new depth scale by interpolation: ym -- f.
    # 1D case.
    if len(arr_f.shape)==1: 
        func_ym_f = interpolate.interp1d(ym, arr_f, kind='linear', fill_value='extrapolate')
        arr_f_ref = func_ym_f(ym_ref)
        # Constant extrapolation when ym_ref < minimum ym
        if (above=='constant') and (ym_ref[0]<ym[0]):
            lgc_above = ym_ref<ym[0]
            arr_f_ref[lgc_above] = arr_f[0]
        #end if
    
    # 3D case.
    elif len(arr_f.shape)==3:
        # Prepare interpolation.
        nx = np.shape(arr_f)[0]
        nz = np.shape(arr_f)[2]
        arr_f_ref = np.empty([nx,len(ym_ref),nz], dtype=float)
        lgc_above = ym_ref<ym[0]
        # Map datacube into new frame.      
        for ii in range(nx):
            for kk in range(nz):
                # Interpolation: ym -- f.
                func_ym_f = interpolate.interp1d(ym, arr_f[ii,:,kk],                 kind='linear', fill_value='extrapolate')
                arr_f_ref[ii,:,kk] = func_ym_f(ym_ref)
                # Constant extrapolation when ym_ref < minimum ym
                if (above=='constant') and lgc_above.any(): 
                    arr_f_ref[ii,lgc_above,kk] = arr_f[ii,0,kk]
            
            #end for
        #end for
    #end if
    
    return arr_f_ref


# In[ ]:




