#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os
import numpy as np
import get_cmd_Lv0
from scipy import interpolate


# In[2]:


def get_reference_frame(grid_name: str, frame: str, num_ss: int, cmd='', cmd_path=None):
    
    # Calculate time-averaged column mass density that represents the 
    # pseudo-Lagrangian frame.
    if frame=='pseudo-Lagrangian':
        if cmd_path is None:
            # Default path of the 'model_ss_cmd.txt' file.
            cmd_path = os.path.join(os.getcwd(), grid_name + '_ss_cmd.txt')
        #end if
        
        mat_ss_cmd = np.loadtxt(cmd_path)
        
        # Check.
        if num_ss>np.shape(mat_ss_cmd)[0]:
            print('''Error: num_ss exceed the maximum snapshot number 
            included in the cmd file!''')
            return
        #end if

        # Calculate the time averaged (over num_ss snapshots) 
        # column mass density for each depth.
        reference_lncmd = np.log( np.mean(mat_ss_cmd[:num_ss,:], axis=0) )
    
    # Define a 1D cmd frame from a cmd datacube. 
    # Suitable for dealing with one shapshot.
    elif frame=='cmd-scale':
        if len(cmd.shape)!=3:
            print('''Error: 3D column mass density is required in this case!''')
            return
        
        lncmd = np.log(cmd)
        # Avoid extrapolation.
        lncmd_min = np.max(lncmd[:,0,:])
        lncmd_max = np.min(lncmd[:,-1,:])
        reference_lncmd = np.linspace( lncmd_min, lncmd_max, int(np.shape(lncmd)[1]) )
    
    else:
        print('''Error: which column mass frame to map into, 
        pseudo-Lagrangian or cmd-scale?''')
        return

    # Return the natural logritham of column mass density.
    return reference_lncmd


# In[3]:


# Interpolate column mass density and arbitrary quantity f 
# to obtain a function f(cmd).
# Then map the physical quantity into reference frame.
# Note: all input must be 1D array.
def interp_cmd(cmd_ref, cmd, arr_f, linear):
    
    if linear:
        # Linear interpolation.
        arr_f_ref = np.interp(cmd_ref, cmd, arr_f)
    else:
        # Spline interpolation.
        func = interpolate.splrep(cmd, arr_f, s=0)
        arr_f_ref = interpolate.splev(cmd_ref, func, der=0)
        
    return arr_f_ref


# In[4]:


# Map variables into new column mass density frame.
# Input: 1. name the stagger-grid.
# 2. which frame to map, pseudo-Lagrangian/cmd-scale.
# 3. number of snapshots used to compute the time averaged column mass density.
# (only used for pseudo-Lagrangian frame)
# 4. density in simulation frame.
# 5. geometric depth.
# 6. the physical quantity we want to map (depth/others).
# 7. interpolation method.
def map_cmd(grid_name: str, frame: str, num_ss: int, arr_rho: np.array, arr_ym: np.array, arr_f: np.array, ref_cmd_path=None, quantity='others', linear=True):
    
    # Get 1D or 3D column mass density.
    cmd = get_cmd_Lv0.get_cmd(rho=arr_rho, ym=arr_ym)
    # Reference column mass scale (1D array).
    lncmd_ref = get_reference_frame(grid_name=grid_name, frame=frame,     num_ss=num_ss, cmd=cmd, cmd_path=ref_cmd_path)
    
    if len(cmd.shape)==1:
        # Map f into new cmd frame by interpolation: ln(cmd) -- f.
        arr_f_ref = interp_cmd(cmd_ref=lncmd_ref, cmd=np.log(cmd),         arr_f=arr_f, linear=linear)
    
    elif len(cmd.shape)==3:
        # Prepare interpolation.
        num_nx = np.shape(cmd)[0]
        num_nz = np.shape(cmd)[2]
        arr_f_ref = np.empty(cmd.shape, dtype=float)
        
        if quantity=='depth':
            # Map geometrical depth into new cmd frame.      
            for ii in range(0,num_nx):
                for kk in range(0,num_nz):
                    # Interpolation: ln(cmd) -- y.
                    arr_f_ref[ii,:,kk] = interp_cmd(cmd_ref=lncmd_ref,                     cmd=np.log(cmd[ii,:,kk]), arr_f=arr_f, linear=linear)
    
        elif quantity=='others':
            # Check: make sure the dimension of cmd and physical quantity are equal.
            if cmd.shape!=arr_f.shape:
                print("""Error: The dimension of density and physical quantity
                must be equal! (Both 1D or both 3D)""")
                return
            
            # Interpolation: ln(cmd) -- f.
            for ii in range(0,num_nx):
                for kk in range(0,num_nz):
                    arr_f_ref[ii,:,kk] = interp_cmd(cmd_ref=lncmd_ref,                     cmd=np.log(cmd[ii,:,kk]), arr_f=arr_f[ii,:,kk], linear=linear)
    
    return arr_f_ref


# In[ ]:




