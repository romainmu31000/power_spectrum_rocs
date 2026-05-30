
# coding: utf-8

# In[1]:

#!/usr/bin/env ipython


# In[2]:

import struct
import numpy as np


# In[3]:

def write_dat(dat_path: str, dic_dat: dict, mhd=False):
    # Flat arrays in C-style order. 

    rho_target_flat = dic_dat['density'].flatten(order='C')
    pden_target_flat_x = dic_dat['momentum_density'].x.flatten(order='C')
    pden_target_flat_y = dic_dat['momentum_density'].y.flatten(order='C')
    pden_target_flat_z = dic_dat['momentum_density'].z.flatten(order='C')
    eden_target_flat = dic_dat['internal_energy_density'].flatten(order='C')
    T_target_flat = dic_dat['temperature'].flatten(order='C')
    if mhd:
        b_target_flat_x = dic_dat['magnetic_field'].x.flatten(order='C')
        b_target_flat_y = dic_dat['magnetic_field'].y.flatten(order='C')
        b_target_flat_z = dic_dat['magnetic_field'].z.flatten(order='C')
    # Start writing.
    f_target = open(dat_path, 'wb')
    # Big byte order!
    size_data = len(rho_target_flat)
    format_str = '>' + 'f' * size_data
    f_target.write(struct.pack(format_str, *rho_target_flat))
    f_target.write(struct.pack(format_str, *pden_target_flat_x))
    f_target.write(struct.pack(format_str, *pden_target_flat_y))
    f_target.write(struct.pack(format_str, *pden_target_flat_z))
    f_target.write(struct.pack(format_str, *eden_target_flat))
    f_target.write(struct.pack(format_str, *T_target_flat))

    if mhd:
        f_target.write(struct.pack(format_str, *b_target_flat_x))
        f_target.write(struct.pack(format_str, *b_target_flat_y))
        f_target.write(struct.pack(format_str, *b_target_flat_z))
    
    # Finish writing.
    f_target.close()
    
    print("'.dat' file written in path \n", dat_path, flush=True)


# In[ ]:



