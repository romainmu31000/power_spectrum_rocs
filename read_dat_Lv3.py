#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import read_meshfile_Lv2
import os

# In[2]:

class vec(object):
    def __init__(self):
        self.x = 0
        self.y = 0
        self.z = 0
# This function reads only one snapshot from a specified grid!
# Ghost layers are excluded by default.
# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. str_dir: full path of the .dat file.
# 4. str_output: choice for output, e.g., 'density'. Default is all.
# 5. noghost: data-cube contains ghost layer or not?
# 6. intensity: output intensity (2D array) or not?
# 7. mhd: read magnetic field or not?
def read_dat(grid_name: str, vmod: str, str_dir: str, str_output='all', noghost=True, intensity=False, mhd=False, msh_path='', text_mesh=False):
    print("currently reading the file {}".format(str_dir))
    # Create vector class.

    
    # Momentum density and magnetic field is vector.
    vec_p_den = vec()
    vec_b = vec()
        
    # Extract the dimension of the data cubes from .msh or .mshtxt file.
    msh_path = str_dir
    print(str_dir,flush = True)
    while msh_path[-1] != '/' or msh_path == str_dir:
        msh_path = msh_path[:-1]
    msh_path = os.path.join(msh_path,grid_name+vmod+'.msh')
    dic_coord = read_meshfile_Lv2.read_meshfile(grid_name=grid_name, vmod=vmod,     choice='dimonly', text_mesh=text_mesh, msh_path=msh_path, noghost=False)
    num_nx = dic_coord['nx']
    num_ny = dic_coord['ny']
    num_nz = dic_coord['nz']
    # Number of cells in the cube
    cells = num_nx * num_ny * num_nz
    
    # Open the files to start reading. Note that the 3D arrays in Python
    # are read from the THIRD DIMENSION FIRST!! This is opposite to IDL.
    dat_file = open(str_dir, 'rb')
    
    # density (remember that the simulation units are not CGS in general)
    sca_rho = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    # staggered x momentum density
    vec_p_den.x = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    # staggered y momentum density
    vec_p_den.y = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    # staggered z momentum density
    vec_p_den.z = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    # internal energy per unit volume
    sca_e_den = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    # temperature
    sca_tt = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    
    if mhd:
        #staggered x magnetic field
        vec_b.x = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),         (num_nz, num_ny, num_nx))
        #staggered y magnetic field
        vec_b.y = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),         (num_nz, num_ny, num_nx))
        #staggered z magnetic field
        vec_b.z = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),         (num_nz, num_ny, num_nx))

    dat_file.close()
    
    # New data cube containing the internal energy per unit mass.
    sca_e_permass = np.divide(sca_e_den, sca_rho)
    
    # Also extract (surface?? not sure) intensity from data cube?
    if intensity:
        sca_inten = sca_tt[:,0,:]
        return sca_inten
    
    # Exclude ghost layers.
    if noghost:
        sca_rho = sca_rho[:,5:-5,:]
        vec_p_den.x = vec_p_den.x[:,5:-5,:]
        vec_p_den.y = vec_p_den.y[:,5:-5,:]
        vec_p_den.z = vec_p_den.z[:,5:-5,:]
        sca_e_den = sca_e_den[:,5:-5,:]
        sca_tt = sca_tt[:,5:-5,:]
        sca_e_permass = sca_e_permass[:,5:-5,:]
        if mhd:
            vec_b.x = vec_b.x[:,5:-5,:]
            vec_b.y = vec_b.y[:,5:-5,:]
            vec_b.z = vec_b.z[:,5:-5,:]
    
    # Returned value depands on your statement.
    if str_output=='density':
        return sca_rho
    elif str_output=='momentum_density':
        return vec_p_den
    elif str_output=='internal_energy':
        return sca_e_den
    elif str_output=='temperature':
        return sca_tt
    elif str_output=='internal_energy_per_mass':
        return sca_e_permass
    elif str_output=='magnetic_field':
        return vec_b
    elif str_output=='all':
        if mhd:
            return sca_rho, vec_p_den, sca_e_den, sca_tt, sca_e_permass, vec_b
        else:
            return sca_rho, vec_p_den, sca_e_den, sca_tt, sca_e_permass
    else:
        print('Error: ' + str_output + ' is not a valid output option.')
        return


# In[ ]:




