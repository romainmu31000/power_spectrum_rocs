
# coding: utf-8

# In[1]:

#!/usr/bin/env ipython


# In[2]:

import struct
import numpy as np


# In[3]:

def write_dat_1_scalar_Lv0(dat_path: str, list_dat: list, mhd=False):
    list_dat = list_dat.flatten(order='C')
    # Start writing.
    f_target = open(dat_path, 'wb')
    # Big byte order!
    for bdata in list_dat:
        f_target.write( struct.pack('>f', float(bdata)) )
    # Finish writing.
    f_target.close()
    
    return print("'.dat' file written in path \n", dat_path, flush=True)


# In[ ]:



