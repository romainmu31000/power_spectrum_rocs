#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
from scipy import interpolate
import read_M15_alpha_tab_Lv0


# In[2]:


# At a given Teff, logg, and [Fe/H] defined in the Stagger-grid, estimate the 
# mixing length parameter by interpolating Magic et al. (2015) table.
def interp_alpha_Tg(alpha_tab_path: str, new_Teff, new_logg, FeH: float, calib: str, quiet=False):

    # Get mixing length parameters calibrated from the Stagger-grid.
    dic_grid_data = read_M15_alpha_tab_Lv0.read_M15_alpha_tab(    alpha_tab_path=alpha_tab_path, FeH=FeH, calib=calib, quiet=quiet)
    
    # Retrieve stellar parameter from dictionary.
    num_grid = len(dic_grid_data.keys())
    arr_Teff = np.empty(num_grid, dtype=float)
    arr_logg = np.empty(num_grid, dtype=float)
    arr_alpha = np.empty(num_grid, dtype=float)
    ii = 0
    for grid_name in dic_grid_data.keys():
        arr_Teff[ii] = dic_grid_data[grid_name]['Teff']
        arr_logg[ii] = dic_grid_data[grid_name]['logg']
        arr_alpha[ii] = dic_grid_data[grid_name]['alpha']

        ii = ii + 1
    #end for

    arr_logTeff = np.log10(arr_Teff)
    # 2D interpolation: alpha_MLT(logT,logg)
    alpha_target = interpolate.griddata(points=(arr_logTeff, arr_logg),     values=arr_alpha, xi=(np.log10(new_Teff), new_logg), method='cubic')

    return alpha_target


# In[3]:


def interp_alpha(alpha_tab_path: str, new_Teff: float, new_logg: float, new_FeH: float, calib: str):
    
    arr_alpha = np.zeros(7)
    arr_FeH = np.array([-4.0, -3.0, -2.0, -1.0, -0.5, 0.0, 0.5])
    ii = 0
    # Teff, logg interpolated alpha_MLT at different [Fe/H].
    for FeH in arr_FeH:
        arr_alpha[ii] = interp_alpha_Tg(alpha_tab_path=alpha_tab_path,         new_Teff=new_Teff, new_logg=new_logg, FeH=FeH, calib=calib, quiet=True)

        ii = ii + 1
    #end for

    # Remove nan
    FeH_alpha = np.stack((arr_FeH, arr_alpha), axis=1)
    FeH_alpha = FeH_alpha[~np.isnan(arr_alpha),:]

    # Metallicity interpolation
    if (len(FeH_alpha[:,1])<2):
        alpha_final = FeH_alpha[0,1]
    else:
        func = interpolate.Akima1DInterpolator(FeH_alpha[:,0], FeH_alpha[:,1])
        alpha_final = float(func(new_FeH))
    
    return alpha_final

