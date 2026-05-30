#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import read_meshfile_Lv2


# In[2]:


# This function reads only one snapshot from a specified grid!
# str_dir: full path of the .dat file.

def read_dat(str_dir: str):
    print("currently reading the file {}".format(str_dir))
        

    # Open the files to start reading. Note that the 3D arrays in Python
    # are read from the THIRD DIMENSION FIRST!! This is opposite to IDL.
    dat_file = open(str_dir, 'rb')
    
    # density (remember that the simulation units are not CGS in general)
    len_f = int(np.fromfile(dat_file, dtype = '>d', count = 1)[0])
    len_k = int(np.fromfile(dat_file, dtype = '>d', count = 1)[0])
    cells = len_k*len_f*230
    power_spectrum = np.reshape(np.fromfile(dat_file, dtype = '>d', count = cells),     (len_f, len_k, 230))
    list_f = np.fromfile(dat_file, dtype = '>d', count = len_f)
    list_k = np.fromfile(dat_file, dtype = '>d', count = len_k)
    dat_file.close()

    return power_spectrum,list_f,list_k