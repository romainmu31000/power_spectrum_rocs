
# coding: utf-8

# In[1]:

#!/usr/bin/env ipython


# In[2]:

import struct
import numpy as np


# In[3]:

def write_dat(dat_path: str, vec_dat: dict):

    pden_target_flat_x = vec_dat.x.flatten(order='C')
    pden_target_flat_y = vec_dat.y.flatten(order='C')
    pden_target_flat_z = vec_dat.z.flatten(order='C')
    size_data = len(pden_target_flat_x)
    format_str = '>' + 'f' * size_data
    # Start writing.
    f_target = open(dat_path, 'wb')
    len_list = len(pden_target_flat_x)
    # Big byte order!
    f_target.write(struct.pack(format_str, *pden_target_flat_x))
    f_target.write(struct.pack(format_str, *pden_target_flat_y))
    f_target.write(struct.pack(format_str, *pden_target_flat_z))

    # Finish writing.
    f_target.close()
    
    return # print("'.dat' file written in path \n", dat_path, flush=True)


# In[ ]:
