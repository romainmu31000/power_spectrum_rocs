#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
from scipy import interpolate
import read_meshfile_Lv2
import read_dat_Lv3
import get_velocity_Lv4
import os

# In[2]:


def fix_Pturb(grid_name: str, vmod: str, Pturb_hav: np.array, dat_file_path: str):
    
    # Read the .msh file to get geometric depth.
    mesh_path = dat_file_path
    while mesh_path[-1]!='/' or mesh_path==dat_file_path:
        mesh_path=mesh_path[:-1]
    mesh_path = os.path.join(mesh_path,grid_name+vmod+'.msh')
    dic_coord = read_meshfile_Lv2.read_meshfile(grid_name=grid_name, vmod=vmod,msh_path=mesh_path)
    ym = dic_coord['y']
    
    # Fix the turbulence pressure at upper-most layers. Linear extrapolation.
    func_Pturb_y = interpolate.interp1d(ym[3:10], np.log(Pturb_hav[3:10]),     kind='linear', fill_value='extrapolate')
    Pturb_hav[0:3] = np.exp( func_Pturb_y(ym[0:3]) )
    
    return Pturb_hav


# In[3]:


# This function returns horizontally averaged turbulence pressure,
# and horizontally averaged turbulence velocity (optional).
# The default option is to calculte the turbulence pressure from its definition.
def get_Pturb(grid_name: str, vmod: str, dat_file_path: str, method=None, fix=True, output_vturb=False):
    
    # Read density from .dat file, read cell centered velocity cube.
    arr_rho = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,     str_dir=dat_file_path, str_output='density')
    vec_velo = get_velocity_Lv4.get_velocity(grid_name, vmod, dat_file_path)
    
    # Calculate the turbulent pressure.
    # ATTENTION: The expression of Pturb is Pturb=rho*v_vert^2,
    # this expression is adopted from the Appendix of Stein & Nordlund 2001 (SN01),
    # and Magic also use this expression to evaluate Pturb in his IDL routine.
    # However, Pturb=rho*u_vert^2 is NOT the definition of turbulent pressure!
    Pturb = np.multiply(arr_rho, np.multiply(vec_velo.y, vec_velo.y))
    Pturb_hav = Pturb.mean(axis=(0,2))

    # Get the horiontal average of rho and rho*v_vert
    rho_hav = arr_rho.mean(axis=(0,2))
    rhovy = np.multiply(arr_rho, vec_velo.y)
    rhovy_hav = rhovy.mean(axis=(0,2))
    
    # The default option is to calculte the turbulence pressure from its definition.
    # However, if 'SN01App' is apecified, we will calculate it using the expression in
    # the Appendix of SN01.
    if method!='SN01App':
        # Compute the turbulence pressure from definition.
        # <Pturb_def>_h = <rho*v_vert^2>_h - [<rho*v_vert>_h^2 / <rho>_h]
        Pturb_hav = Pturb_hav - np.divide(np.multiply(rhovy_hav, rhovy_hav), rho_hav)
    
    # Smooth the turbulence pressure at upper-most layers?
    if fix: Pturb_hav = fix_Pturb(grid_name=grid_name, vmod=vmod, Pturb_hav=Pturb_hav,dat_file_path=dat_file_path)
        
    # Compute turbulence velocity in vertical direction?
    # vy_turb = v_y - <rho*v_vert>_h / <rho>_h.
    if output_vturb:
        vy_turb = np.empty(np.shape(vec_velo.y), dtype=float)
        for ii in range(len(rho_hav)):
            vy_turb[:,ii,:] = vec_velo.y[:,ii,:] - rhovy_hav[ii]/rho_hav[ii]
            
        hav_vy_turb = vy_turb.mean(axis=(0,2))
        # Return the horizontally averaged turbulence pressure 
        # and vertial turbulence velocity.
        return Pturb_hav, hav_vy_turb
    #end if
    
    return Pturb_hav