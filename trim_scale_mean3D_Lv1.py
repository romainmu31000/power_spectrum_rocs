#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import minimize
from scipy.interpolate import Akima1DInterpolator, UnivariateSpline
import get_cut_index_Lv0


# In[2]:


# Select the "physical part" of the mean 3D model, then scale it based on the 
# location of the density inflection.
# Input: 1. dic_m3d -- dictionary contains various <3D> quantities.
# 2. lst_quan -- list of physical quantities to be trimmed and scaled.
# 3. P_ref -- type of reference pressure, Pther or Ptot?
# 4. minimize_plogrho_plogP -- minimize plogrho/plogP function to get the pressure at "dip"?
# If False, simply take the smallest point in plogrho_plogP array as "dip".
def trim_scale_mean3D(dic_m3d: dict, lst_quan: list, P_ref: str, minimize_plogrho_plogP: bool, ind_dip=None, ind_P_inv=None, ind_min_sad=None, plot=False):
    
    # Check the existence of keys.
    if ( not set(['rho', P_ref]).issubset(dic_m3d.keys()) ):
        print('Error: input dictionary does not contain all required keys.')
        return
    #end if
    
    #----------Select "physical part" of the mean model that is----------#
    #----------------not influenced by boundaries effects----------------#
    if (ind_P_inv is None) or (ind_min_sad is None):
        if (set(['ym', 'sad']).issubset(dic_m3d.keys())):
            ind_P_inv, ind_min_sad = get_cut_index_Lv0.get_cut_index(            sad=dic_m3d['sad'], ym=dic_m3d['ym'], Ptot=dic_m3d[P_ref], plot=plot)
            
        else:
            print('Error: input dictionary does not contain all required keys.')
            return
        #end if
    #end if
    
    # Cut the mean structure, convert to log10 if necessary
    dic_m3d_cut = dict()
    for quan in lst_quan: 
        if (quan=='Gamma_ad'):
            dic_m3d_cut.update({quan: dic_m3d[quan][ind_P_inv:ind_min_sad]})
        else:
            dic_m3d_cut.update({quan: np.log10(dic_m3d[quan][ind_P_inv:ind_min_sad])})
        #end if
    #end for
    del dic_m3d
    
    #----------------Obtain the location of the density inflection point----------------#
    # Compute plogrho_plogP from the trimmed structure.
    plogrho_plogP = np.gradient(dic_m3d_cut['rho'], dic_m3d_cut[P_ref])
    # The minimum of plogrho_plogP, the density inflection/jump point used to 
    # scale different mean 3D models.
    if (ind_dip is None): ind_dip = np.argmin(plogrho_plogP)
    
    if minimize_plogrho_plogP:
        # plogrho/plogP as a function of logP near the minimum of plogrho_plogP
        func = UnivariateSpline(x=dic_m3d_cut[P_ref][ind_dip-5:ind_dip+5],         y=plogrho_plogP[ind_dip-5:ind_dip+5], k=3, s=0)
        # Minimize the function above
        min_result = minimize(func, x0=dic_m3d_cut[P_ref][ind_dip],         bounds=((dic_m3d_cut[P_ref][ind_dip-3], dic_m3d_cut[P_ref][ind_dip+3]),),         method='powell')

        if (min_result.success):
            logP_dip = min_result.x
        else:
            print('Warning: unable to get logP at minimum plogrho_plogP by \n' +             'function minimization. Use the minimum point of array \n' +             'plogrho_plogP instead.')
            logP_dip = dic_m3d_cut[P_ref][ind_dip]
        #end if

    else:
        logP_dip = dic_m3d_cut[P_ref][ind_dip]
    #end if

    # Plot logP vs plogrho/plogP?
    if plot:
        plt.figure(figsize=(12,4))
        plt.axvline(x=logP_dip, color='grey', linestyle='dotted', linewidth=1)
        plt.plot(dic_m3d_cut[P_ref][ind_dip-40:ind_dip+40],         plogrho_plogP[ind_dip-40:ind_dip+40], 'k+')
        plt.xlabel(r'$\log P$')
        plt.ylabel(r'$\partial\log\rho / \partial\log P$')
        plt.minorticks_on()
        plt.show()
        plt.close()
    #end if
    print('logP at the minimum of plogrho_plogP:', logP_dip, '\n')

    #----Scale the trimmed mean structure according to the density inflection point----#
    # Value of physical quantities at the density inflection point.
    dic_quan_dip = dict()
    if (minimize_plogrho_plogP):
        for quan in lst_quan: 
            if (quan==P_ref):
                dic_quan_dip.update({quan: logP_dip})
            else:
                func_q_P = Akima1DInterpolator(dic_m3d_cut[P_ref], dic_m3d_cut[quan], axis=0)
                dic_quan_dip.update({quan: func_q_P(logP_dip)})
            #end if
        #end for
    else:
        for quan in lst_quan: dic_quan_dip.update({quan: dic_m3d_cut[quan][ind_dip]})
    #end if

    # Scaled pressure and density
    dic_quan_scale = dict()
    for quan in lst_quan: dic_quan_scale.update(    {quan: dic_m3d_cut[quan] - dic_m3d_cut[quan][ind_dip]})

    return dic_quan_scale, dic_quan_dip


# In[ ]:




