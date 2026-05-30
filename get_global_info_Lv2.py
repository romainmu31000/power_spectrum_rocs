#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import (MultipleLocator, AutoMinorLocator)
import read_hav_Lv0, get_filename_Lv1


# In[2]:


def get_global_info(grid_name: str, vmod: str, num_ss: int, tav=True, plot=True):
    
    # Collect the path of .hav file, which contains averaged T_eff and g 
    # for each snapshot.
    lst_hav_path = get_filename_Lv1.get_filename(    grid_name=grid_name, vmod=vmod, choice='.hav')
    
    arr_Teff = np.zeros(num_ss, dtype=float)
    arr_g = np.zeros(num_ss, dtype=float)
    arr_vycm = np.zeros(num_ss, dtype=float)
    ii = 0
    for hav_file in lst_hav_path:
        # Read the header of .hav file.
        dic_header = read_hav_Lv0.read_hav(hav_file, header_only=True)
        arr_Teff[ii] = dic_header['teff']
        arr_g[ii] = dic_header['gy']
        # Vertical velocity of center-of-mass
        arr_vycm[ii] = dic_header['uycm']
        
        ii = ii + 1
        # Exit if exceed the snapshot number we specified.
        if ii >= num_ss: break
    #end for
    
    # Time averaged quantities
    tav_Teff = np.mean(arr_Teff)
    tav_g = np.mean(arr_g)
    tav_vycm = np.mean(arr_vycm)
    
    # And standard deviation in T_eff.
    std_Teff = np.std(arr_Teff)
    print('Effective temperature and Surface gravity for model ' + grid_name)
    print(tav_Teff, tav_g, '  (in simulation unit)')
    print('Standard deviation in effective temperature: ', std_Teff)
    
    # Plot effective temperature and vertical velocity of center-of-mass
    # as a function of snapshot?
    if plot:
        # Reset deafult font size.
        plt.rc('font', size=12)
        
        plt.plot(arr_Teff, 'k*')
        plt.axhline(y=tav_Teff, color='grey')
        plt.hlines(y=[tav_Teff-std_Teff, tav_Teff+std_Teff],         xmin=-1, xmax=num_ss+1, colors='grey', linestyle='--')
        plt.xlabel('Snapshot index', color='black')
        plt.ylabel(r'$T_{\rm eff}$  [K]', color='black')
        plt.xlim([-0.1,num_ss+0.1])
        plt.savefig('fig_' + grid_name + '_ss_Teff.pdf', bbox_inches='tight')
        plt.close()
        
        fig, ax = plt.subplots(figsize=(13,5))
        ax.plot(arr_vycm, 'b-+', linewidth=1)
        ax.axhline(y=tav_vycm, color='grey', linestyle='dotted', linewidth=1)
        ax.set_xlabel('Snapshot index', color='black')
        ax.set_ylabel(r'$v_{y,\rm cm}$', color='black')
        ax.xaxis.set_minor_locator(MultipleLocator(20))
        ax.set_xlim([-0.1,num_ss+0.1])
        plt.savefig('fig_' + grid_name + '_ss_vycm.pdf', bbox_inches='tight')
        plt.close()
    #end if
    
    if tav:
        return dict( {'Teff': tav_Teff, 'g': tav_g} )
    else:
        return dict( {'Teff': arr_Teff, 'g': arr_g} )


# In[4]:


#get_global_info(grid_name='sun', vmod='02', num_ss=2)


# In[ ]:




