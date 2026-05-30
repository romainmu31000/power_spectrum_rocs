#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import matplotlib.pyplot as plt


# In[2]:


# Choose a location (in 3D model) where we match the averaged 3D model to 1D model.
# Input: 1. name of model
# 2. Dictionary contains averaged 3D data, including geometric depth, temperature, 
# adiabatic temperature gradient etc.
# 3. If we need information for 1D-3D coupling.
# 4. plot=True/False determines whether figures are plotted for checking.
# Optional: 5. P_ref: reference pressure scale, 
# 6. dlogP: only relevant if info_1D3D=True. Difference between the pressure at the
# matching point and the density inflection point.
def get_3D_match_point(model_name: str, dic_tav_3D: dict, info_1D3D: bool, plot: bool, P_ref='Pther', dlogP=1.2):
    
    # Check keys in the input dictionary first
    if info_1D3D:
        set_quan = set(['ym', 'Pther', 'Pturb', 'Ptot', 'T', 'grad_ad', 'rho'])
    else:
        set_quan = set(['ym', 'Pther', 'Pturb', 'Ptot', 'T', 'grad_ad'])
    #end if
    if ( not set_quan.issubset(dic_tav_3D.keys()) ):
        print('Error: input dictionary does not contain all required keys.')
        return
    #end if
    
    # Default font size in plot.
    plt.rc('font', size=12)
    
    # Horizontal- and time-averaged quantities.
    ym = dic_tav_3D['ym']
    tav_Pturb = dic_tav_3D['Pturb']
    ny = len(ym)
    
    # From experience, turbulent pressure should increase inward in near-surface region. 
    # Therefore, a decrease of P_turb with incresing geometric depth may due to 
    # boundary effects. We find out the maximum of P_turb near the bottom of simulation box,
    # and move slightly outward (toward surface) to determine the matching point.
    index_mp_Pturb = np.argmax(tav_Pturb) - 10
    
    grad_T = np.gradient(np.log(dic_tav_3D['T']), np.log(dic_tav_3D['Ptot']))
    # Super-adiabatic gradient, approaching to 0 as we move to interior. 
    # Therefore it is an indicator of bottom boundary effect. 
    # We determine the matching point from this criteria by finding 
    # the minimum grad_T - grad_ad near the bottom of simulation box.
    super_ad = grad_T - dic_tav_3D['grad_ad']
    index_mp_ad = np.argmin(super_ad[-60:]) + (ny - 60)
    
    # Now two matching point location determined from two principles.
    # The final result will be the one that is nearer to the surface.
    index_mp = min(index_mp_Pturb, index_mp_ad)
    
    dic_result = dict( {'index_mp': index_mp, 'y_mp': ym[index_mp],     'T_mp': dic_tav_3D['T'][index_mp], 'Pther_mp': dic_tav_3D['Pther'][index_mp],     'Pturb_mp': tav_Pturb[index_mp]} )
    
    if info_1D3D:
        # Determine the minimum of plogrho/plogP, the density inflection/jump point 
        # for the 1D-3D coupling method.
        plogrho_plogP = np.gradient(np.log10(dic_tav_3D['rho']), np.log10(dic_tav_3D[P_ref]))
        ind_dip = np.argmin(plogrho_plogP)
        # The matching point is normally P_DIP*10^1.2, where P_DIP is the pressure at
        # the density inflection point.
        logP_m3D= np.log10(dic_tav_3D[P_ref][ind_dip]) + dlogP
        ind_m3d = np.argmin(np.abs(dic_tav_3D[P_ref] - 10.0**logP_m3D))
        
        dic_result.update({'index_m3d': ind_m3d,         'logP_m3D': logP_m3D, 'T_m3d': dic_tav_3D['T'][ind_m3d]})
    #end if
    
    
    if plot:
        if info_1D3D: 
            plt.axvline(x=ym[ind_m3d], color='gray', linestyle='dotted', linewidth=1)
            plt.plot(ym[ind_m3d-1:], tav_Pturb[ind_m3d-1:], 'b+')
        #end if
        plt.plot(ym[-60:], tav_Pturb[-60:], 'b+')
        plt.plot(ym[index_mp_Pturb], tav_Pturb[index_mp_Pturb], 'ro', label='Matching point')
        plt.xlabel('Geometric depth  [Mm]')
        plt.ylabel(r'$\langle P_{\rm turb} \rangle$  [$10^5$ dynes/$\rm cm^2$]')
        plt.legend()
        plt.savefig('fig_' + model_name + '_mp_Pturb.pdf', bbox_inches='tight')
        plt.show()
        plt.close()
        
        if info_1D3D: 
            plt.axvline(x=ym[ind_m3d], color='gray', linestyle='dotted', linewidth=1)
            plt.plot(ym[ind_m3d-1:], super_ad[ind_m3d-1:], 'm^')
        #end if
        plt.plot(ym[-60:], super_ad[-60:], 'm^')
        plt.plot(ym[index_mp_ad], super_ad[index_mp_ad], 'ko', label='Matching point')
        plt.xlabel('Geometric depth  [Mm]')
        plt.ylabel(r'$\nabla_T - \nabla_{\rm ad}$')
        plt.legend()
        plt.savefig('fig_' + model_name + '_mp_superad.pdf', bbox_inches='tight')
        plt.show()
        plt.close()
    #end if

    return dic_result


# The actual temperature gradient is defined as
# \begin{equation}
# \nabla_T \equiv \frac{d\ln T}{d\ln P}.
# \end{equation}
# Here
# \begin{equation}
# \nabla_T = \frac{d\ln \langle T \rangle}{d\ln\langle P_{\rm tot} \rangle},
# \end{equation}
# total pressure is used.

# In[ ]:




