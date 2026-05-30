
# coding: utf-8

# In[1]:

#!/usr/bin/env ipython


# In[2]:

import numpy as np
import fgong2ascii


# In[3]:

# Program to write ADIPLS model file.
# Input: 1. Full path of the ADIPLS model file to write.
# 2. Full path of the FGONG model file.
# 3. Dictionary with local AMDL variables.
# 4. The length of one data in FGONG model file, 
# default 27 corresponds to MESA FGONG format.
def write_adipls_model(amdl_path: str, fgong_path: str, dic_amdl_data: dict, fgong_data_length=27):
    
    #------------------------Read FGONG file------------------------#
    fgong_data = fgong2ascii.load_fgong(filename=fgong_path, N=fgong_data_length)
    
    # Total mass of the star.
    M_star = fgong_data['glob'][0]
    # Radius of photosphere.
    R_phot = fgong_data['glob'][1]
    
    # Values at stellar center.
    # (R_phot^2/P)*(d^2P/dr^2)
    fgong_d2P_c = fgong_data['glob'][10]
    # (R_phot^2/rho)*(d^2rho/dr^2)
    fgong_d2rho_c = fgong_data['glob'][11]
    fgong_rho_c = fgong_data['var'][-1,4]
    fgong_Pther_c = fgong_data['var'][-1,3]
    fgong_Gamma_c = fgong_data['var'][-1,9]
    
    #-----------------------Prepare AMDL data-----------------------#
    # Header
    num_zone = len(dic_amdl_data['x'])
    lst_header = list([1, num_zone, 5])
    
    # Global variables.
    glo5 = -fgong_d2P_c / fgong_Gamma_c
    glo6 = -fgong_d2rho_c
    glo7 = -1.0
    glo8 = 0.0
    lst_global = list([M_star, R_phot, fgong_Pther_c, fgong_rho_c,     glo5, glo6, glo7, glo8])
    
    # Local data, check the sequencef first, must from stellar center to sruface.
    mat_data = np.empty([num_zone,6], dtype=float)
    if dic_amdl_data['x'][0]<dic_amdl_data['x'][-1]:
        print('Original amdl data align from center to surface.')
        
        mat_data[:,0] = dic_amdl_data['x']
        mat_data[:,1] = dic_amdl_data['A1']
        mat_data[:,2] = dic_amdl_data['A2']
        mat_data[:,3] = dic_amdl_data['A3']
        mat_data[:,4] = dic_amdl_data['A4']
        mat_data[:,5] = dic_amdl_data['A5']
    elif dic_amdl_data['x'][0]>dic_amdl_data['x'][-1]:
        print('Original amdl data align from surface to center, will be reversed.')
        
        mat_data[:,0] = dic_amdl_data['x'][::-1]
        mat_data[:,1] = dic_amdl_data['A1'][::-1]
        mat_data[:,2] = dic_amdl_data['A2'][::-1]
        mat_data[:,3] = dic_amdl_data['A3'][::-1]
        mat_data[:,4] = dic_amdl_data['A4'][::-1]
        mat_data[:,5] = dic_amdl_data['A5'][::-1]
        
    
    #----------------Write AMDL model----------------#
    amdl_file = open(amdl_path, 'w')
    
    # Header
    for ii in range(3): amdl_file.write( "{:10d}".format(lst_header[ii]) )
    
    amdl_file.write('\n')
    
    # Global data.
    for ii in range(8):
        amdl_file.write( "{:-20.13e}".format(lst_global[ii]) )
        
        if (ii+1)%4==0: amdl_file.write('\n')
    
    # Local data.
    counter = 0
    for ii in range(num_zone):
        for jj in range(6):
            amdl_file.write( "{:-20.13e}".format(mat_data[ii,jj]) )
            counter = counter + 1
            
            if counter%4==0: amdl_file.write('\n')
                
    # Finish
    amdl_file.close()
    return print('AMDL model file written in path \n', amdl_path)


# In[ ]:



