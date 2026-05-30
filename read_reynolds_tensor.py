#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import read_meshfile_Lv2


# In[2]:


# This function reads only one snapshot from a specified grid!
# Ghost layers are excluded by default.
# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. str_dir: full path of the .dat file.
# 4. str_output: choice for output, e.g., 'density'. Default is all.
# 5. noghost: data-cube contains ghost layer or not?
# 6. intensity: output intensity (2D array) or not?
# 7. mhd: read magnetic field or not?
def read_dat(grid_name: str, vmod: str, str_dir: str, noghost=True, msh_path='', text_mesh=False):
    print("currently reading the file {}".format(str_dir))

    # Extract the dimension of the data cubes from .msh or .mshtxt file.
    dic_coord = read_meshfile_Lv2.read_meshfile(grid_name=grid_name, vmod=vmod,     choice='dimonly', text_mesh=text_mesh, msh_path=msh_path, noghost=False)
    num_nx = dic_coord['nx']
    num_ny = dic_coord['ny']
    num_nz = dic_coord['nz']
    # Number of cells in the cube
    cells = num_nx * num_ny * num_nz
    
    # Open the files to start reading. Note that the 3D arrays in Python
    # are read from the THIRD DIMENSION FIRST!! This is opposite to IDL.
    dat_file = open(str_dir, 'rb')
    tensor = np.zeros((num_nx,num_ny,num_nz,3,3))
    # density (remember that the simulation units are not CGS in general)
    tensor[:,:,:,0,0] = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    tensor[:,:,:,0,1] = tensor[:,:,:,1,0] = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    tensor[:,:,:,2,0] = tensor[:,:,:,0,2] = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    tensor[:,:,:,1,1] = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    tensor[:,:,:,1,2] = tensor[:,:,:,2,1] = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    tensor[:,:,:,2,2] = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
   
    dat_file.close()

    # Exclude ghost layers.
    if noghost:
        tensor = tensor[5:-5,5:-5,5:-5,:,:]
    
    # Returned value depands on your statement.
    return tensor




