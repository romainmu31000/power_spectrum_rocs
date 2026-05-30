#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import matplotlib.pyplot as plt
import CEOStab, get_filename_Lv1, read_dat_Lv3, read_hav_Lv0, smooth_boxcar_Lv0
import os

# In[2]:


# Compute buoyancy frequency using pseudo-Lagrangian-averaged 3D data.
# Both input and output values are in simulation unit.
# Input: 1. name and version of 3D model.
# 2. Dictionary with pseudo-Lagrangian-averaged 3D data.
# 3. Correction term due to turbulence, 'gas_Gamma', 'reduced_Gamma' or no correction.
# 4. Plot for checking or not?
# 5. Output quantity. 'N2_div_g' means output the square of buoyancy frequency
# devided by gravitational acceleration, 
# 'N2' will give the square of buoyancy frequency.
# 6. Smooth=True/False. Smooth N^2/g or not?
def get_buoyancy_N2(grid_name: str, vmod: str, dic_tav_3D: dict, plot: bool, dir_path:str,corr_type=None, form='N2_div_g', smooth=True):
    
    #--------------------------Prepare data--------------------------#
    tav_ym = dic_tav_3D['ym']
    tav_T = dic_tav_3D['T']
    tav_rho = dic_tav_3D['rho']
    tav_Pther = dic_tav_3D['Pther']
    tav_Pturb = dic_tav_3D['Pturb']
    tav_Gamma_ad = dic_tav_3D['Gamma_ad']
    tav_grad_ad = dic_tav_3D['grad_ad']

    # Obtain the path of EOS table, a random .dat and .hav file of this grid.
    eos_path = os.path.join(dir_path,'EOSrhoe.tab')
    dat_path = os.listdir(dir_path)
    for i in (dat_path):
        if i.endswith(".dat"):
            dat_path=os.path.join(dir_path,i)
        
    # Get trial interal energy per mass from an arbitrary snapshot of this simulation.
    arr_em_trial = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,     str_dir=dat_path, str_output='internal_energy_per_mass')
    # Horizontal average at constant geometric depth.
    hav_em_trial = arr_em_trial.mean(axis=(0,2))
    
    # Open the EOS table and read it. Physical quantities in the table are in cgs units.
    eosfile = CEOStab.CEOStab(tabfile=eos_path)
    
    # Compute interal energy per mass that is consistent with current rho and T.
    em_from_eos = eosfile.reverse_rhoetab_get_e(vari=tav_T, lnrho=np.log(tav_rho*1e-7),     e_init=hav_em_trial*1e+12, linear_interp_in_lookup_eos=False) * 1e-12
    
    # (dlnP_ther/dlne_m)_{rho}
    dlnPther_dlnem = eosfile.lookup_eos(np.log(tav_rho*1e-7),     np.log(em_from_eos*1e+12), 0, 1, linear=False)
    # (dlnT/dlne_m)_{rho}
    dlnT_dlnem = eosfile.lookup_eos(np.log(tav_rho*1e-7),     np.log(em_from_eos*1e+12), 2, 1, linear=False)
    # chi_rho = (dlnP/dlnrho)_{T}
    chirho = eosfile.lookup_eos(np.log(tav_rho*1e-7),     np.log(em_from_eos*1e+12), 0, 2, linear=False)
    # chi_T = (dlnP/dlnT)_{rho}
    chiT = dlnPther_dlnem / dlnT_dlnem
    
    #---------------------Calculate buoyancy frequency---------------------#
    # 1. N^2 without turbulent pressure.
    # Actual temperature gradient without turbulent pressure, 
    # computed from the mean stratification.
    grad_T = np.gradient(np.log(tav_T), np.log(tav_Pther))
    # Super-adiabatic gradient, approaching to 0 as we move to interior. 
    super_ad = grad_T - tav_grad_ad
    # The reciprocal of thermal pressure scale height.
    recip_HP = np.gradient(np.log(tav_Pther), tav_ym)
    # Stellar interior book Eq.5.35
    BVN_squ_ori_div_g = recip_HP * (chiT/chirho) * (-super_ad)
    
    # 2. the correction term from turbulent pressure.
    if corr_type=='reduced_Gamma':
        # Reduced Gamma approximation: Gamma_re = (Pther/Ptot)*Gamma_ad
        BVN_squ_corr_div_g = (-np.gradient(tav_Pturb, tav_ym) / tav_Pther) / tav_Gamma_ad
    
    elif corr_type=='gas_Gamma':
        # Normal Gamma_ad.
        f_turb = tav_Pturb / tav_Pther
        BVN_squ_corr_div_g = -np.gradient(f_turb, tav_ym) /         ( (1.0 + f_turb) * tav_Gamma_ad )
    
    else:
        # No correction
        BVN_squ_corr_div_g = np.zeros(BVN_squ_ori_div_g.shape, dtype=float)
    #end if
    
    # Final buoyancy frequency.
    BVN_squ_div_g = BVN_squ_ori_div_g + BVN_squ_corr_div_g
    
    # Smooth the final buoyancy frequency or not?
    if smooth: BVN_squ_div_g = smooth_boxcar_Lv0.smooth_boxcar(    arr=BVN_squ_div_g, kernel_width=5)
    
    if plot:
        plt.plot(tav_ym, BVN_squ_div_g, 'g-', label='Final')
        plt.plot(tav_ym, BVN_squ_ori_div_g, 'r--', label='Original')
        plt.plot(tav_ym, BVN_squ_corr_div_g, 'b:', label='Correction')
        plt.xlabel('Depth  [Mm]', fontsize=12)
        plt.ylabel(r'$N^2/g \; \rm [Mm]^{-1}$', fontsize=12)
        plt.legend(fontsize=12)
        plt.show()
        plt.savefig("buancy.png")
        plt.close()
    #end if
    
    # Choose the output quantity -- N^2/g or N^2?
    if form=='N2_div_g':
        ans = BVN_squ_div_g
    elif form=='N2':
        hav_path = get_filename_Lv1.get_filename(        grid_name=grid_name, vmod=vmod, choice='.hav')[0]
        # Read gravitational acceleration (in simulation unit) from .hav file.
        dic_hav_header = read_hav_Lv0.read_hav(hav_path=hav_path, header_only=True)
        g_y = dic_hav_header['gy']
        
        ans = g_y * BVN_squ_div_g
    else:
        print('''Error: improper output form, use 'N2_div_g' or 'N2'.''')
        return
    #end if
        
    return ans


# # No turbulent pressure, Stellar interior book Eq.5.35
# \begin{equation}
# N_{\rm ori}^2 = \frac{\mathfrak{g}}{\lambda_P}\frac{\chi_T}{\chi_\rho} (\nabla_{\rm ad} - \nabla_T),
# \end{equation}
# where
# \begin{align}
# \lambda_P &= -\left(\frac{d\ln P_{\rm ther}}{dr} \right)^{-1} = 
# \left(\frac{d\ln P_{\rm ther}}{dy} \right)^{-1},
# \\
# \nabla_T &= \frac{d\ln T}{d\ln P_{\rm ther}}.
# \end{align}
# # With turbulent pressure, reduced $\Gamma_1$
# \begin{align}
# N^2 &= \mathfrak{g}\left( \frac{1}{\Gamma_1 P_{\rm ther}}\frac{dP_{\rm tot}}{dr} - 
# \frac{1}{\rho}\frac{d\rho}{dr} \right),
# \\
# N^2 &= \mathfrak{g}\left( \frac{1}{\Gamma_1 P_{\rm ther}}\frac{dP_{\rm ther}}{dr} - 
# \frac{1}{\rho}\frac{d\rho}{dr} \right) + 
# \frac{\mathfrak{g} }{\Gamma_1 P_{\rm ther}}\frac{dP_{\rm turb}}{dr},
# \\
# \frac{N^2}{\mathfrak{g}} &= \frac{1}{\lambda_P}\frac{\chi_T}{\chi_\rho} 
# (\nabla_{\rm ad} - \nabla_T) + \frac{1}{\Gamma_1 P_{\rm ther}}\frac{dP_{\rm turb}}{dr}.
# \end{align}
# # With turbulent pressure, $\Gamma_1$
# \begin{align}
# N^2 &= \mathfrak{g}\left( \frac{1}{\Gamma_1 P_{\rm tot}}\frac{dP_{\rm tot}}{dr} - 
# \frac{1}{\rho}\frac{d\rho}{dr} \right),
# \\
# N^2 &= \mathfrak{g}\left( \frac{1}{\Gamma_1}\frac{d\ln P_{\rm ther}}{dr} - 
# \frac{1}{\rho}\frac{d\rho}{dr} \right) + 
# \frac{\mathfrak{g} }{\Gamma_1}\frac{d\ln(1+f_{\rm turb})}{dr},
# \\
# \frac{N^2}{\mathfrak{g}} &= \frac{1}{\lambda_P}\frac{\chi_T}{\chi_\rho} 
# (\nabla_{\rm ad} - \nabla_T) + \frac{1}{\Gamma_1 (1+f_{\rm turb})} \frac{df_{\rm turb}}{dr}
# \end{align}
# where $f_{\rm turb}=P_{\rm turb}/P_{\rm ther}$.

# In[ ]:




