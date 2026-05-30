#!/usr/bin/env python
# coding: utf-8

# In[1]:


import sys
import numpy as np
from scipy import interpolate


# In[2]:


# Interpolate mean 3D structure based on the method described in Jorgensen et al. 2017.
# Input: 1. lst_model, arr_Teff, arr_logg -- list of model names, their 
# effective temperature and logg. The three input must have one-to-one correspondence.
# 2. dic_quan_dip -- dictionary contains arrays, specifying values at the density
# inflection point. The arrays must also correspond to lst_model. Structure: quantity: array
# 3. dic_scale -- Scaled mean structure. Structure: quantity > model.
# if itp_to_ref_P=False, it must be defined at a uniform reference logP' values.
# 4. P_ref -- what pressure is used as reference? Pther or Ptot
# 4. Teff_target, logg_target -- Teff and logg to be interpolated to, must be array.
# 5. lst_quan, lst_quan_itp -- list of quantities considered, must include "P_ref"
# 6. nPp -- number of points in the reference logP' array
# 7. itp_method -- interpolation method, cubic or linear
# Optional: 8. itp_to_ref_P -- specify if we need to interpolate the input mean structure 
# to a uniform reference logP' array.
# If itp_to_ref_P=False, this implies the mean structures are already defined on reference
# logP' values hence interpolation is not necessary.
# If itp_to_ref_P=True and arr_logPp set, interpolate to logP' values in arr_logPp.
# If itp_to_ref_P=True and arr_logPp not set, compute reference arr_logPp in the code.
def interp_mean3D(lst_model: list, arr_Teff, arr_logg, dic_quan_dip: dict, dic_scale: dict, P_ref: str, Teff_target: np.ndarray, logg_target: np.ndarray, lst_quan: list, lst_quan_itp: list, nPp: int, itp_method: str, itp_to_ref_P=True, arr_logPp=None):
    
    nmod = len(lst_model)
    nitp = len(Teff_target)
    
    # Basic check of inputs.
    if (len(arr_Teff)!=nmod) or (len(arr_logg)!=nmod):
        sys.exit('Error: the shape of arr_Teff or arr_logg is problematic.')
    elif (len(dic_quan_dip[P_ref])!=nmod):
        sys.exit('Error: the shape of arrays in dic_quan_dip is problematic.')
    elif (list(dic_scale[P_ref].keys())!=lst_model):
        sys.exit('Error: models stored in dic_scale is not consistent with lst_model.')
    elif (Teff_target.shape!=logg_target.shape):
        sys.exit('Error: target Teff and logg do not have the same shape.')
    #end if
    
    #--------------Quantities at the density inflection point--------------#
    dic_quan_dip_target = dict()
    for quan in lst_quan:
        # Interpolate on (logTeff, logg) plane to get quantities at the 
        # density inflection point.
        dic_quan_dip_target.update({quan: interpolate.griddata(        points=(np.log10(arr_Teff), arr_logg), values=dic_quan_dip[quan],         xi=(np.log10(Teff_target), logg_target), method=itp_method, fill_value='nan')})
    #end for

    # Check if the input (Teff, logg) combination of out of coverage.
    for ii in range(nitp):
        val = dic_quan_dip_target[P_ref][ii]
        if (val!=val):
            print('Warning: 2D (logTeff, logg) interpolation returns nan, \n' +             'suggesting the target Teff and logg is out of range.')
            print('Target Teff =', Teff_target[ii])
            print('Target logg =', logg_target[ii])
        #end if
    #end for
    
    #-------------Interpolate the scaled mean structure to reference logP'-------------#
    if itp_to_ref_P:
        #~~~~~~~~~~~Compute reference logP' array if arr_logPp not set~~~~~~~~~~~#
        if (arr_logPp is None):
            # The maximum of logP'_min (the lower limit) and the minimum of logP'_max
            # (the upper limit) are used to define the range of reference logP'.
            all_logPp_l = -1e99
            all_logPp_u =  1e99
            for model in dic_scale[P_ref].keys():
                if (dic_scale[P_ref][model].max()<=all_logPp_u): 
                    all_logPp_u = dic_scale[P_ref][model].max()
                if (dic_scale[P_ref][model].min()>=all_logPp_l): 
                    all_logPp_l = dic_scale[P_ref][model].min()
            #end for
            print('The reference log(P/P_dip) array:')
            print('log(P/P_dip)_min, log(P/P_dip)_max, #points =',             all_logPp_l, all_logPp_u, nPp)
            arr_logPp = np.linspace(all_logPp_l, all_logPp_u, nPp)
            
        else:
            # If arr_logPp set, check its size first.
            if (len(arr_logPp)!=nPp): sys.exit(            'Error: the size of input array arr_logPp is inconsistent with nPp.')
        #end if
        #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    
        # Define the reference scaled log total pressure and corresponding quantities.
        dic_scale_ref = dict({P_ref: arr_logPp})
        for quan in lst_quan_itp: dic_scale_ref.update(        {quan: np.zeros([nmod,nPp], dtype=float)})

        # Step 1. Piecewise cubic interpolation to get f'(logP') for all models.
        for mm in range(nmod): # Loop over model
            model = lst_model[mm]

            for quan in lst_quan_itp:
                func_fp_logPp = interpolate.Akima1DInterpolator(                x=dic_scale[P_ref][model], y=dic_scale[quan][model])
                dic_scale_ref[quan][mm,:] = func_fp_logPp(dic_scale_ref[P_ref])
            #end for
        #end for
    
    else:
        # If itp_to_ref_P=False, just rearrange dic_scale into suitable format.
        dic_scale_ref = dict()
        for quan in lst_quan: # Loop over physical quantities
            dic_scale_ref.update({quan: np.zeros([nmod,nPp], dtype=float)})
            
            for mm in range(nmod): # Loop over model
                model = lst_model[mm]
                dic_scale_ref[quan][mm,:] = dic_scale[quan][model]
            #end for
        #end for
    #end if
    
    # Step 2. Get the interpolated, scaled quantity for all reference logP'.
    dic_target = dict()
    dic_scale_target = dict()
    for quan in lst_quan: 
        dic_target.update({quan: np.zeros([nitp,nPp], dtype=float)})
        dic_scale_target.update({quan: np.zeros([nitp,nPp], dtype=float)})
    #end for

    for yy in range(nPp): # Loop over all reference logP'
        # At a given logP', interpolate in (logTeff, logg) plane to get quantities 
        # at desired Teff and logg.
        for quan in lst_quan_itp:
            dic_scale_target[quan][:,yy] = interpolate.griddata(            points=(np.log10(arr_Teff), arr_logg), values=dic_scale_ref[quan][:,yy],             xi=(np.log10(Teff_target), logg_target), method=itp_method, fill_value='nan')
        #end for
    #end for
    
    #------------------------Interpolated quantities------------------------#
    # Pressure
    if itp_to_ref_P:
        for ii in range(nitp): dic_target[P_ref][ii,:] =         dic_scale_ref[P_ref] + dic_quan_dip_target[P_ref][ii]
    else:
        for ii in range(nitp): dic_target[P_ref][ii,:] =         dic_scale_ref[P_ref][ii,:] + dic_quan_dip_target[P_ref][ii]
    #end if
    
    # Other interpolated quantities
    for quan in lst_quan_itp:
        for ii in range(nitp): dic_target[quan][ii,:] =         dic_scale_target[quan][ii,:] + dic_quan_dip_target[quan][ii]
    #end for
    
    return dic_target, dic_quan_dip_target, dic_scale_target, dic_scale_ref


# In[ ]:




