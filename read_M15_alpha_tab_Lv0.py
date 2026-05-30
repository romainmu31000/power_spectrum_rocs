#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np


# In[2]:


# Read the mixing length parameter table given by Magic et al. 2015,
# output a dictionary that includes these data and grid name.
def read_M15_alpha_tab(alpha_tab_path: str, FeH: float, calib: str, quiet=False):
    
    arr_alpha = np.empty(1000, dtype=float)
    arr_Teff = np.empty(1000, dtype=float)
    arr_logg = np.empty(1000, dtype=float)
    
    #------------------------Read table------------------------#
    alpha_file = open(alpha_tab_path, 'r')
    
    ii = 0
    for line in alpha_file:
        if float(line.split()[2])==FeH:
            # Mixing length parameter calibrated using bottom entropy or entropy difference.
            if (calib=='alpha_sbot'):
                alpha_MLT = float( line.split()[11] )
            elif (calib=='alpha_ds'):
                alpha_MLT = float( line.split()[12] )
            else:
                print('Error: calib ' + calib + ' is not supported.')
                return
            #end if

            if (alpha_MLT==0.0):
                if not quiet: print('Bad alpha values at \n Teff =',  line.split()[0],                 'logg = ', line.split()[1], '[Fe/H] = ', line.split()[2])
            else:
                arr_Teff[ii] = float( line.split()[0] )
                arr_logg[ii] = float( line.split()[1] )
                arr_alpha[ii]= alpha_MLT

                ii = ii + 1
            #end if
            
        else:
            continue
        #end if
    #end for
    alpha_file.close()

    num_grid = ii
    arr_Teff = arr_Teff[:num_grid]
    arr_logg = arr_logg[:num_grid]
    arr_alpha = arr_alpha[:num_grid]
    
    #---------------------------Gather data---------------------------#
    dic_glo_data = dict()
    for ii in range(num_grid):
        # Adbundance data.
        if FeH==0.0:
            str_FeH = 'm00'
            Z_val = 0.1348639555e-1
            Teff_grid = np.array(            [4000, 4500, 4700, 5000, 5500, 5777, 6000, 6500, 7000], dtype=float)
        elif FeH==0.5:
            str_FeH = 'p05'
            Z_val = 0.4143930213e-1
            Teff_grid = np.array(            [4000, 4500, 5000, 5500, 5777, 6000, 6500, 7000], dtype=float)
        elif FeH==-0.5:
            str_FeH = 'm05'
            Z_val = 0.4304466902e-2
            Teff_grid = np.array(            [4000, 4500, 5000, 5500, 5777, 6000, 6500, 7000], dtype=float)   
        elif FeH==-1.0:
            str_FeH = 'm10'
            Z_val = 0.2733553426e-2
            Teff_grid = np.array(            [4000, 4500, 5000, 5500, 5777, 6000, 6500, 7000], dtype=float)
        elif FeH==-2.0:
            str_FeH = 'm20'
            Z_val = 0.2740295091e-3
            Teff_grid = np.array(            [4000, 4500, 5000, 5500, 5777, 6000, 6500, 7000], dtype=float)
        elif FeH==-3.0:
            str_FeH = 'm30'
            Z_val = 0.2740971092e-4
            Teff_grid = np.array(            [4000, 4500, 5000, 5500, 5777, 6000, 6500, 7000], dtype=float)
        elif FeH==-4.0:
            str_FeH = 'm40'
            Z_val = 2.741038712e-6
            Teff_grid = np.array(            [4000, 4500, 5000, 5500, 5777, 6000, 6500, 7000], dtype=float)
        #end if

        index_Teff = np.argmin( np.abs(arr_Teff[ii] - Teff_grid) )
        str_T = 't' + str( int(Teff_grid[index_Teff]/100) )
        if str_T=='t57': str_T = 't5777'

        str_logg = 'g' + str( int(round(arr_logg[ii], 1)*10) )

        dic_glo_data.update( {str_T + str_logg + str_FeH:         {'Teff': arr_Teff[ii], 'logg': arr_logg[ii],         'Fe/H': FeH, 'Z': Z_val, 'alpha': arr_alpha[ii]} } )
        
        
    return dic_glo_data
