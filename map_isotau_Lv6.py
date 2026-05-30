#!/usr/bin/env python
# coding: utf-8

# In[1]:


import sys
import numpy as np
import read_meshfile_Lv2, read_dat_Lv3, get_velocity_Lv4, get_tau_Lv5
from scipy import interpolate


# In[2]:


# Interpolate physical quantity and (the logarithm of)
# Rosseland mean optical depth to obtain a function f(tau_Ross).
def interp_isotau(log_ref_tau, arr_tau_1D, arr_1D, linear: bool):
            
    if linear:
        # Linear interpolation.
        return np.interp(log_ref_tau, arr_tau_1D, arr_1D)
    else:
        # Spline interpolation.
        func_f_tau = interpolate.splrep(arr_tau_1D, arr_1D, s=0)
        # Map the physical quantity into new tau_Ross scale.
        # When log_ref_tau is outside the reference optical depth scale, 
        # return the boundary value of f (don't extrapolate).
        return interpolate.splev(log_ref_tau, func_f_tau, der=0, ext=3)
        #func_f_tau = interpolate.interp1d(x=arr_tau_1D, y=arr_1D, \
        #kind='cubic', fill_value='extrapolate')
        #return func_f_tau(log_ref_tau)


# In[3]:


# Input: 1. grid_name and vmod -- name and version of stagger grid.
# 2. quantity -- which physical quantity to map (depth, density, temperature etc.)
# 3. dat_path and hav_path -- the full path of snapshot to be processed.
# 4. linear -- linear interpolation or Spline?
# 5. case -- determine the Rossepand optical depth scale, can be 'wholebox', 
# 'limitedtau' or 'limitedtau_with_surf'.
# Optional: 6. log_taumin(max), num_tau -- define the optical depth scale.
# 7. g_surf -- surface gravity in simulation unit, might be useful for function get_tau
# 8. arr_datacube -- if quantity is 'other' then need to provide this.
def map_isotau(grid_name: str, vmod: str, quantity: str, dat_path: str, hav_path: str, linear: bool, case: str, log_taumin=-5.0, log_taumax=5.0, num_tau=101, g_surf=None, arr_datacube=0):
    
    # Read coordinate.
    dic_coord = read_meshfile_Lv2.read_meshfile(grid_name=grid_name, vmod=vmod)
    num_nx = dic_coord['nx']
    num_ny = dic_coord['ny']
    num_nz = dic_coord['nz']
    arr_ym = dic_coord['y']
    
    # Compute Rosseland mean optical depth, in simulation unit.
    arr_tau = get_tau_Lv5.get_tau(grid_name=grid_name, vmod=vmod,     dat_path=dat_path, hav_path=hav_path, g_surf=g_surf, reference='Ross')
    
    #--------------------Construct the reference tau scale--------------------#
    # Determine the range of tau, reference tau_Ross is in log10 form.
    if case=='wholebox':
        log_ref_tau = np.empty(num_ny, dtype=float)
        for jj in range(num_ny): log_ref_tau[jj] = np.log10(np.mean(arr_tau[:,jj,:]))
        
    elif case=='limitedtau':
        log_ref_tau = np.linspace(log_taumin, log_taumax, num_tau)
    elif case=='limitedtau_with_surf':
        # Add tau = 2/3 to reference scale.
        log_ref_temp = np.append(        np.linspace(log_taumin, log_taumax, num_tau-1), np.log10(2.0/3.0))
        log_ref_tau = np.sort(log_ref_temp)
    else:
        sys.exit("""Error: Need to say how to determine the tau scale, 
        fix the upper and lower limit of tau or not? 
        (case can be 'wholebox', 'limitedtau' or 'limitedtau_with_surf')""")
    #end if
    
    # Determine the size of the returned quantity.
    arr_isotau = np.empty([num_nx,len(log_ref_tau),num_nz], dtype=float)
    
    #----------------------Map to reference frame----------------------#
    list_quantity = list(['depth', 'density', 'velocity', 'internal_energy',     'temperature', 'internal_energy_per_mass', 'other'])
    if quantity not in list_quantity:
        sys.exit("""Error: 'quantity' must be: 'depth', 'density', 'velocity', 
        'internal_energy', 'temperature', 'internal_energy_per_mass'
        or 'other'. """)
    #end if
    
    # Map the geometric depth into iso-tau surface.
    if quantity=='depth':
        # Interpolate by calling an external function.
        for ii in range(num_nx):
            for kk in range(num_nz):
                arr_isotau[ii,:,kk] = interp_isotau(log_ref_tau=log_ref_tau,                 arr_1D=arr_ym, arr_tau_1D=np.log10(arr_tau[ii,:,kk]), linear=linear)
            #end for
        #end for
        
        result = arr_isotau
                
    elif quantity=='velocity':
        velo = get_velocity_Lv4.get_velocity(grid_name=grid_name, vmod=vmod,         dat_file_path=dat_path)
        temp_x = np.empty(arr_isotau.shape, dtype=float)
        temp_y = np.empty(arr_isotau.shape, dtype=float)
        temp_z = np.empty(arr_isotau.shape, dtype=float)
        for ii in range(num_nx):
            for kk in range(num_nz):
                temp_x[ii,:,kk] = interp_isotau(log_ref_tau=log_ref_tau,                 arr_1D=velo.x[ii,:,kk], arr_tau_1D=np.log10(arr_tau[ii,:,kk]),                 linear=linear) 
                temp_y[ii,:,kk] = interp_isotau(log_ref_tau=log_ref_tau,                 arr_1D=velo.y[ii,:,kk], arr_tau_1D=np.log10(arr_tau[ii,:,kk]),                 linear=linear)
                temp_z[ii,:,kk] = interp_isotau(log_ref_tau=log_ref_tau,                 arr_1D=velo.z[ii,:,kk], arr_tau_1D=np.log10(arr_tau[ii,:,kk]),                 linear=linear)
            #end for
        #end for
        
        result = dict({'vx': temp_x, 'vy': temp_y, 'vz': temp_z})
                
    else:
        # An arbitrary data cube that we want to map to iso-tau frame.
        if quantity=='other':
            # Check data cube first.
            if (arr_datacube==0).all(): sys.exit('Error: please provide 3D data cube!')
            
            if (arr_datacube.shape!=(num_nx,num_ny,num_nz)):
                sys.exit("Error: dimension of input data cube doesn't match simulation!")
            #end if
        
        else:
            # if quantities are 'density', 'internal_energy', 
            # 'temperature' or 'internal_energy_per_mass'.
            arr_datacube = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,             str_dir=dat_path, str_output=quantity)
        #end if
        
        # Interpolate by calling an external function.
        # function: log(f) -- log10(tau)
        for ii in range(num_nx):
            for kk in range(num_nz):
                arr_isotau[ii,:,kk] = np.exp( interp_isotau(log_ref_tau=log_ref_tau,                 arr_1D=np.log(arr_datacube[ii,:,kk]),                 arr_tau_1D=np.log10(arr_tau[ii,:,kk]), linear=linear) )
            #end for
        #end for
    
        result = arr_isotau
    #end if
    
    return log_ref_tau, result


# In[9]:


'''
import get_filename_Lv1

grid_name = 'sun'
vmod = '02'

dat_path = get_filename_Lv1.get_filename(grid_name=grid_name, vmod=vmod, choice='.dat')[-1]
hav_path = get_filename_Lv1.get_filename(grid_name=grid_name, vmod=vmod, choice='.hav')[-1]
'''


# In[10]:


#log_tau_ref, dic_v = map_isotau(grid_name=grid_name, vmod=vmod, \
#quantity='velocity', dat_path=dat_path, hav_path=hav_path, linear=True, \
#case='limitedtau_with_surf', num_tau=102)


# In[ ]:




