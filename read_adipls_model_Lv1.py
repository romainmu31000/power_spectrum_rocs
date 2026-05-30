
# coding: utf-8

# In[1]:

#!/usr/bin/env ipython


# In[2]:

import numpy as np
import glo_phys_const_Lv0


# In[3]:

# Program to read ADIPLD model file.
# Input: 1. Full path of the ADIPLS model file.
# 2. choice, if ='Prho' also compute and output pressure and density in cgs unit.
# Output: Dictionary that contains ADIPLS model plus density and pressure profile.
def read_adipls_model(amdl_path: str, choice=''):
    
    glo_phys_const_Lv0.glo_phys_const()
    
    #glo_para_Lv0.glo_para()
    # Open the Standard Solar Model (SSM) file.
    #amdl_file = open(glo_para_Lv0.AMDL_DIR + '/amdl.l5bi.d.15.p2.for', 'r')
    
    #----------Read the ADIPLS model file----------#
    amdl_file = open(amdl_path, 'r')
    
    # The number of grid point, it is now 2400+1.
    num_grid = int(np.fromfile(amdl_file, dtype='i4', count=3, sep=' ')[1])
    # Read the file element-by-element. The first eight element contains 
    # [total mass, total radius, central pressure, central densty,...]
    # (in cgs unit). Then comes [x, A_1, A_2, A_3, A_4, A_5] values
    # at each grid point. All of them are defined in the adipls note.
    num_elem = 8+num_grid*6

    ii = 0
    arr_data = np.empty(num_elem, dtype='f8')
    while True:
        arr_data[ii] = np.fromfile(amdl_file, dtype='f8', count=1, sep=' ')
        ii = ii + 1
        # Exit loop in the end of file.
        if ii==num_elem: break
            
    amdl_file.close()
    #-------------------------------------------#
    
    arr_summary = arr_data[0:8]
    arr_x = arr_data[8::6]
    arr_A1 = arr_data[9::6]
    arr_A2 = arr_data[10::6]
    arr_A3 = arr_data[11::6]
    arr_A4 = arr_data[12::6]
    arr_A5 = arr_data[13::6]
    
    dic_amdl = dict( {'summary': arr_summary, 'x': arr_x,     'A1': arr_A1, 'A2': arr_A2, 'A3': arr_A3, 'A4': arr_A4, 'A5': arr_A5} )
    
    # Return pressure and density profile.
    if choice=='Prho':
        # Constants. G_const = 6.67232e-8
        M_star = arr_summary[0]
        R_star = arr_summary[1]
    
        # Calculate pressure and density profile from the SSM.
        arr_pres = np.empty(num_grid, dtype='f8')
        arr_rho = np.empty(num_grid, dtype='f8')
        arr_pres[0] = arr_summary[2]
        arr_rho[0] = arr_summary[3]
        for jj in range(1,num_grid):
            arr_pres[jj] = ( (glo_phys_const_Lv0.G_CONST * M_star**2) /             (4.0*np.pi * R_star**4) ) *             ( (arr_x[jj]**2 * arr_A1[jj]**2 * arr_A5[jj]) /             (arr_A2[jj] * arr_A3[jj]) )
    
            arr_rho[jj] = ( M_star / (4.0*np.pi * R_star**3) ) *             (arr_A1[jj] * arr_A5[jj])
            
        dic_amdl.update( {'P': arr_pres, 'rho': arr_rho} )
    
    return dic_amdl


# In[ ]:



