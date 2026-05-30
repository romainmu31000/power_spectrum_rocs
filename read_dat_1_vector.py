#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import read_meshfile_Lv2
import os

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
    # Create vector class.
    class vec(object):
        def __init__(self):
            self.x = 0
            self.y = 0
            self.z = 0
    
    # Momentum density and magnetic field is vector.
    vector = vec()
        
    # Extract the dimension of the data cubes from .msh or .mshtxt file.
    mesh_path = str_dir
    while mesh_path[-1] != '/' or mesh_path == str_dir:
        mesh_path = mesh_path[:-1]
    mesh_path = os.path.join(mesh_path,grid_name+vmod+'.msh')
    dic_coord = read_meshfile_Lv2.read_meshfile(grid_name=grid_name, vmod=vmod, choice='dimonly', noghost=False,text_mesh=text_mesh, msh_path=mesh_path)
    num_nx = dic_coord['nx']
    num_ny = dic_coord['ny']
    num_nz = dic_coord['nz']
    # Number of cells in the cube
    cells = num_nx * num_ny * num_nz
    
    # Open the files to start reading. Note that the 3D arrays in Python
    # are read from the THIRD DIMENSION FIRST!! This is opposite to IDL.
    dat_file = open(str_dir, 'rb')
    
    #vector value
    vector.x = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    vector.y = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    vector.z = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))

    dat_file.close()
    # Exclude ghost layers.
    if noghost:
        vector.x = vector.x[:,5:-5,:]
        vector.y = vector.y[:,5:-5,:]
        vector.z = vector.z[:,5:-5,:]
        
    # Returned value depands on your statement.
    return vector
# In[ ]:




# This function reads only one snapshot with matrix form from a specified grid!
# Ghost layers are excluded by default.
# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. str_dir: full path of the .dat file.
# 4. str_output: choice for output, e.g., 'density'. Default is all.
# 5. noghost: data-cube contains ghost layer or not?
# 6. intensity: output intensity (2D array) or not?
# 7. mhd: read magnetic field or not?
def read_dat_2(grid_name: str, vmod: str, str_dir: str, noghost=True, msh_path='', text_mesh=False):
    print("currently reading the file {}".format(str_dir))
    # Create vector class.
    class vec(object):
        def __init__(self):
            self.x = 0
            self.y = 0
            self.z = 0
    
    # Momentum density and magnetic field is vector.
    vector = vec()
        
    # Extract the dimension of the data cubes from .msh or .mshtxt file.
    mesh_path = str_dir
    while mesh_path[-1] != '/' or mesh_path == str_dir:
        mesh_path = mesh_path[:-1]
    mesh_path = os.path.join(mesh_path,grid_name+vmod+'.msh')
    dic_coord = read_meshfile_Lv2.read_meshfile(grid_name=grid_name, vmod=vmod,     choice='dimonly', text_mesh=text_mesh, msh_path=mesh_path, noghost=False)
    num_nx = dic_coord['nx']
    num_ny = dic_coord['ny']
    num_nz = dic_coord['nz']
    # Number of cells in the cube
    cells = num_nx * num_ny * num_nz
    
    # Open the files to start reading. Note that the 3D arrays in Python
    # are read from the THIRD DIMENSION FIRST!! This is opposite to IDL.
    dat_file = open(str_dir, 'rb')
    
    #vector value
    vector.x = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    vector.y = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))
    vector.z = np.reshape(np.fromfile(dat_file, dtype = '>f', count = cells),     (num_nz, num_ny, num_nx))

    dat_file.close()
    # Exclude ghost layers.
    if noghost:
        vector.x = vector.x[:,5:-5,:]
        vector.y = vector.y[:,5:-5,:]
        vector.z = vector.z[:,5:-5,:]
        
    # Returned value depands on your statement.
    return [vector.x,vector.y,vector.z]
# In[ ]: