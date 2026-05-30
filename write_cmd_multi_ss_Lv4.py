#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os, gc
import numpy as np
import get_filename_Lv1, read_meshfile_Lv2, read_dat_Lv3, get_cmd_Lv0


# In[2]:


# This function returns a .txt file which contains the 
# column mass density for each snapshot.
# The number of snapshots to be read must be specified.
def write_cmd_multi_ss(grid_name: str, vmod: str, num_ss: int):
    
    # Find the path of .dat file first.
    list_file_name = get_filename_Lv1.get_filename(    grid_name=grid_name, vmod=vmod, choice='.dat')
    
    # Read the dimension of the data cube.
    dic_coord = read_meshfile_Lv2.read_meshfile(grid_name=grid_name, vmod=vmod)
    num_ny = dic_coord['ny']
    arr_ym = dic_coord['y']
    
    # Create a matrix -- snapshot number vs cmd
    mat_ss_cmd = np.empty([num_ss, num_ny], dtype=float)
    ii = 0
    for str_file_name in list_file_name:
        print('Processing ' + str_file_name + '  ...', flush=True)
        
        # Read the density data cube.
        arr_rho = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,         str_dir=str_file_name, str_output='density')
        # Perform the horizontal averaging for density.
        hav_rho = arr_rho.mean(axis=(0,2))
        # Calculate the column mass density for each snapshot 
        # and store the data into a matrix.
        mat_ss_cmd[ii,:] = get_cmd_Lv0.get_cmd(ym=arr_ym, rho=hav_rho)
        
        # Free some memory.
        del arr_rho, hav_rho
        gc.collect()
        
        ii = ii + 1
        # Loop control: make sure we do not exceed the size of the matrix.
        if ii >= num_ss: break
    #end for
    
    # Rerurn a file that contains column mass density of each snapshot.
    # The file is stored in current directory.
    file_path = os.path.join(os.getcwd(), grid_name + '_ss_cmd.txt')
    np.savetxt(file_path, mat_ss_cmd)
    
    print('File written in path: \n', file_path, flush=True)
    return 


# In[4]:


#write_cmd_multi_ss(grid_name='sun', vmod='02', num_ss=2)


# In[ ]:




