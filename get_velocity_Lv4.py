
# coding: utf-8

# In[1]:

#!/usr/bin/env ipython


# In[2]:

import numpy as np
import stag_up_Lv0, read_dat_Lv3


# In[3]:

def get_velocity(grid_name: str, vmod: str, dat_file_path: str):
    
    # Create vector class.
    class vec(object):
        def __init__(self):
            self.x=0
            self.y=0
            self.z=0
        
    vec_p_den_up = vec()
    vec_velo = vec()
    
    # Read density from .dat file,
    sca_rho = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,     str_dir=dat_file_path, str_output='density')
    # Read momentum density, include ghost layers for now. 
    vec_p_den = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,     str_dir=dat_file_path, str_output='momentum_density', noghost=False)
    
    # Obtain the cell centered momentum density. 
    # (The momentum density vector evaluated from simulation is face centered.)
    # To be consistent with the code, ghost layers are included in this operation.
    vec_p_den_up.x = stag_up_Lv0.stag_up(vec_p_den.x, 'x')
    vec_p_den_up.y = stag_up_Lv0.stag_up(vec_p_den.y, 'y')
    vec_p_den_up.z = stag_up_Lv0.stag_up(vec_p_den.z, 'z')
    
    # Remove ghost layers now.
    vec_p_den_up.x = vec_p_den_up.x[:,5:-5,:]
    vec_p_den_up.y = vec_p_den_up.y[:,5:-5,:]
    vec_p_den_up.z = vec_p_den_up.z[:,5:-5,:]

    # Calcuate cell centered velocity.
    # Note: scalars (such as density) are computed on the center of each cell.
    vec_velo.x = np.divide(vec_p_den_up.x, sca_rho)
    vec_velo.y = np.divide(vec_p_den_up.y, sca_rho)
    vec_velo.z = np.divide(vec_p_den_up.z, sca_rho)
    
    return vec_velo


# In[ ]:



