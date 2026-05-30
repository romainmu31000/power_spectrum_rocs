#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import read_meshfile_Lv2


# In[2]:


# Calculate the size of simulation box in three direction.
# Input: 1. Name and version of grid.
# 2. Include ghost layers or not?
# Output: Dictionary contains:
# A. number of mesh points in three direction.
# B. Simulation domain in three direction (approximate value in vertical direction).
# C. Minimum and maximum vertical grid spacing, and horizontal grid spacing. 
def get_simu_domain(grid_name: str, vmod: str, noghost: bool):
    
    # Read the entire .msh file.
    dic_coord = read_meshfile_Lv2.read_meshfile(    grid_name=grid_name, vmod=vmod, noghost=noghost)
    num_nx = dic_coord['nx']
    num_ny = dic_coord['ny']
    num_nz = dic_coord['nz']
    
    # Horizontal grid spacing.
    dx = (dic_coord['x'][-1] - dic_coord['x'][0]) / (num_nx-1)
    dz = (dic_coord['z'][-1] - dic_coord['z'][0]) / (num_nz-1)
    
    # Vertical grid spacing.
    arr_dy = np.abs(np.diff(dic_coord['y']))
    #arr_dy = np.zeros([num_ny-1], dtype=float)
    #for ii in range(num_ny-1): arr_dy[ii] = np.abs(dic_coord['y'][ii+1] - dic_coord['y'][ii])
    
    # Box size in each dimension.
    size_x = dx * num_nx
    size_y = (0.5*arr_dy[-1] + dic_coord['y'][-1]) - dic_coord['y'][0]
    size_z = dz * num_nz
    
    return dict( {'nx': num_nx, 'ny': num_ny, 'nz': num_nz,     'size_x': size_x, 'size_y': size_y, 'size_z': size_z,     'dx': dx, 'dy_min': min(arr_dy), 'dy_max': max(arr_dy)} )


# In[3]:


'''
import glo_para_Lv0

glo_para_Lv0.glo_para()
glo_para_Lv0.EXP = 'newgrid'

grid_name = 't50g27m00'
vmod = '03'
'''


# In[4]:


#dic_domain = get_simu_domain(grid_name=grid_name, vmod=vmod, noghost=False)
#print(dic_domain)


# In[5]:


'''
print('dy_min/dx = ', dic_domain['dy_min']/dic_domain['dx'])
print('2*dy_min = ', dic_domain['dy_min']*2)
print('2*dy_max = ', dic_domain['dy_max']*2)
print('2*dx = ', dic_domain['dx']*2)
'''


# In[ ]:




