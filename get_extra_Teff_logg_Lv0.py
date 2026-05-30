#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import (MultipleLocator, AutoMinorLocator)
from scipy.interpolate import griddata


# In[2]:


# Get extra (Teff,logg) combinations, which is used to generate artifical mean 3D model
# for use in the GARSTEC code. See Jorgensen et al. 2021 Appendix B for motivation.
# This routine is hard-coded and applicable to the Stagger-grid only.
def get_extra_Teff_logg(arr_Teff_stag, arr_logg_stag, Teff_step=100.0, logg_step=0.25, plot=True):
    
    # Initial Teff and logg array.
    arr_Teff_extra = np.arange(4000.0, 7000.0, Teff_step)
    arr_logg_extra = np.arange(1.5, 5.1, logg_step)
    # (Teff,logg) mesh
    Teff_grid, logg_grid = np.meshgrid(arr_Teff_extra, arr_logg_extra)
    # Now each value in the Teff and logg array corresponds to an artificial model.
    arr_Teff_extra = Teff_grid.flatten()
    arr_logg_extra = logg_grid.flatten()
    
    
    # Exclude the combinations where the Stagger model exists.
    lgc_close = np.empty(arr_Teff_extra.shape, dtype=bool)
    for ii in range(len(arr_Teff_extra)):
        # Stagger models nearly identical to this logg.
        lgc_same_logg = np.abs(arr_logg_extra[ii] - arr_logg_stag)<0.001
        # For models with same logg, any models with very close Teff?
        if lgc_same_logg.any():
            lgc_close[ii] = np.any( np.min(            np.abs(arr_Teff_extra[ii] - arr_Teff_stag[lgc_same_logg]))<(Teff_step/2.0) )
        else:
            lgc_close[ii] = False
        #end if
    #end for
    arr_logg_extra = arr_logg_extra[~lgc_close]
    arr_Teff_extra = arr_Teff_extra[~lgc_close]
    
    # This is to determine which combination defined above is outside the coverage of 
    # the Stagger-grid. (Teff,logg) values outside the Stagger-grid will give nan.
    arr_outside_grid = griddata(points=(np.log10(arr_Teff_stag), arr_logg_stag),     values=np.ones(arr_logg_stag.shape),     xi=(np.log10(arr_Teff_extra), arr_logg_extra), method='cubic', fill_value='nan')
    
    lgc_outside_grid = np.isnan(arr_outside_grid)
    
    if plot:
        ax = plt.subplot(111)
        ax.plot(arr_Teff_extra[~lgc_outside_grid], arr_logg_extra[~lgc_outside_grid],         'ko', markersize=3)
        ax.plot(arr_Teff_stag, arr_logg_stag, 'r*', markersize=4.5)
        ax.xaxis.set_major_locator(MultipleLocator(500))
        ax.xaxis.set_minor_locator(MultipleLocator(100))
        ax.yaxis.set_major_locator(MultipleLocator(0.5))
        ax.yaxis.set_minor_locator(MultipleLocator(0.25))
        ax.set_xlim([7100,3800])
        ax.set_ylim([5.1,1.4])
        plt.show()
        plt.close()
    #end if
    
    return arr_Teff_extra[~lgc_outside_grid], arr_logg_extra[~lgc_outside_grid]


# In[ ]:




