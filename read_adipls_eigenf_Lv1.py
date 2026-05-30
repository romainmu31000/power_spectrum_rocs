#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import glo_phys_const_Lv0


# In[2]:


# Read mode eigen-function file (usually named amde...) calculated by ADIPLS.
# Input: 1. The full path of amde file.
# 2. radialmode=True/False. Read radial mode only? 
# 3. The maximum number of mode to read (default=50).
# Output: Dictionary that contains the position array 
# (normalized by radius of photosphere), mode short summary data, 
# mode eigen-frequency and scaled p-mode eigenfunction. 
# NOTE: if radialmode=True, only (scaled) radial eigenfunction will be returned. 
def read_adipls_eigenf(amde_path: str, radialmode: bool, max_num_mode=50):
    
    # Physical constants.
    glo_phys_const_Lv0.glo_phys_const()
    
    # Open the p-mode eigenfunction file calculated from the Standard Solar Model (SSM).
    amde_file = open(amde_path, 'r')

    # The number of grid point, it is 2400 in the SSM.
    num_grid = np.fromfile(amde_file, dtype='i4', count=1, sep=' ')[0]
    # Position array (radius/R_sun) of the SSM. 
    arr_grid = np.fromfile(amde_file, dtype='f8', count=num_grid, sep=' ')
    
    # arr_cs contains basic info. of the mode.
    # arr_result contains scaled radial and horizontal component of mode eigenfunction.
    arr_cs = np.empty([max_num_mode,38], dtype='f8')
    arr_result = np.empty([max_num_mode, num_grid*2], dtype='f8')
    # Initialize the index number.
    num_count = 0
    while (num_count<=max_num_mode):
        #-----------------The grand summary-----------------!
        # Read the index number, exit if end of file.
        one_line = amde_file.readline()
        if one_line=='':
            break
        else:
            num_count = int( one_line.split()[0] )
        #end if
        
        arr_cs[num_count-1,:] =         np.reshape(np.fromfile(amde_file, dtype='f8', count=38, sep=' '), (1,38))
    
        # This is the degree (l number) of the mode.
        # If deal with pure radial modes, skip l neq 0 modes.
        if (radialmode and bool(arr_cs[num_count-1,17])): break

        # These are "empty" numbers in data file, 12 in total. 
        # They can have wrong format.
        amde_file.readline()
        amde_file.readline()
        amde_file.readline()
        amde_file.readline(40)
        #dummy = np.fromfile(amde_file, dtype='f8', count=2, sep='-')
        #dummy = np.fromfile(amde_file, dtype='f8', count=2, sep='-')
        #dummy = np.fromfile(amde_file, dtype='f8', count=2, sep='-')
        #dummy = np.fromfile(amde_file, dtype='f8', count=2, sep='-')
        #dummy = np.fromfile(amde_file, dtype='f8', count=8, sep=' ')
        
        #--------------Mode eigenfunction data--------------!
        arr_result[num_count-1,:] = np.reshape(        np.fromfile(amde_file, dtype='f8', count=num_grid*2, sep=' '), (1,num_grid*2))

    amde_file.close()

    # Split the (scaled) radial and horizontal component of eigenfunction.
    arr_y1 = arr_result[:num_count-1,0::2]
    arr_y2 = arr_result[:num_count-1,1::2]
    
    #-----------Calculate (angular) eigen-frequency-----------!
    # Constants (in cgs unit).
    M_star = arr_cs[0,1]
    R_phot = arr_cs[0,2]
    # The square of angular frequency omega^2, in cgs unit.
    # See Eq.2.4 in ADIPLS note.
    arr_omega_squ = (glo_phys_const_Lv0.G_CONST*M_star / R_phot**3) *     arr_cs[:num_count-1,19]
    
    # Return value.
    dic_amde = dict( {'x': arr_grid, 'summary': arr_cs[0:num_count-1,:],     'y1': arr_y1, 'omega2': arr_omega_squ} )
    
    if not radialmode: dic_amde.update( {'y2': arr_y2} )

    return dic_amde


# In[ ]:




