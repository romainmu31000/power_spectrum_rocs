#!/usr/bin/env python
# coding: utf-8

# In[1]:


import sys
import numpy as np
import glo_phys_const_Lv0, get_filename_Lv1, load_av_data_Lv0, read_adipls_model_Lv1
import get_3D_match_point_Lv0, get_1D_match_point_Lv0, get_mr_above_AM_Lv1
import get_buoyancy_N2_Lv4, get_Gamma_from_Ptot_Lv6


# In[2]:


# Combine 1D standard solar model with mean 3D model atmosphere.
# Input: 1. grid_name, vmod -- name and version of the 3D model.
# 2. num_ss -- total number of simulation snapshots.
# 3. amdl_path -- full path of the SSM in amdl format.
# 4. mean3D_dir -- directory where the mean 3D model is stored.
# 5. mean3D_hdf5 -- are mean 3D data in HDF5 format?
# 6. lst_3D_quan -- list of mean 3D physical quantities.
# 7. corr_turb -- how to treat Gamma_1 and correct buoyancy frequency in the presence 
# of turbulent pressure? Can be 'gas_Gamma' (the usual case) or 'reduce_Gamma'
# NOTE: need to check if the implementation is consistent.
# 8. P_choice -- 'Ptot' or 'Pther'. Choose the latter means ignore turbulent pressure.
def patch_SSM(grid_name: str, vmod: str, num_ss: int, amdl_path: str, mean3D_dir: str, mean3D_hdf5: bool, lst_3D_quan: str, corr_turb: str, P_choice: str, plot: bool,dir_path:str, output_3D_mr_only=False):
    
    # Constants.
    glo_phys_const_Lv0.glo_phys_const()
    G_const = glo_phys_const_Lv0.G_CONST
    
    #----------Collect horizontal- and time-averaged 3D data----------#
    # HDF5 format?
    if mean3D_hdf5:
        dic_tav_3D = load_av_data_Lv0.load_av_hdf5_data(grid_name=grid_name,         data_dir=mean3D_dir, lst_quan=lst_3D_quan, tav=True, simulation_unit=True)
    else:
        dic_tav_3D = load_av_data_Lv0.load_av_data(grid_name=grid_name,         data_dir=mean3D_dir, num_ss=num_ss, lst_quan=lst_3D_quan, tav=True)
    #end if
    
    # Retrieve physical quantities.
    tav_rho = dic_tav_3D['rho']
    tav_Pther = dic_tav_3D['Pther']
    # Use thermal + turbulent or only thermal as total pressure?
    tav_Ptot = dic_tav_3D[P_choice]
    # Adiabatic index from thermal pressure.
    tav_Gamma_ad = dic_tav_3D['Gamma_ad']
    
    tav_N2_div_g = get_buoyancy_N2_Lv4.get_buoyancy_N2(grid_name=grid_name,     vmod=vmod, dic_tav_3D=dic_tav_3D,dir_path=dir_path, corr_type=corr_turb, plot=plot)
    
    # Get matching point location and corresponding temperature, pressure for one model.
    dic_match_info = get_3D_match_point_Lv0.get_3D_match_point(    model_name=grid_name, dic_tav_3D=dic_tav_3D, info_1D3D=False, plot=plot)

    # Index, pressures, density at 3D matching point, cgs unit.
    index_3D_mp = dic_match_info['index_mp']
    Pther_3D_mp = dic_match_info['Pther_mp']*1e+5
    Pturb_3D_mp = dic_match_info['Pturb_mp']*1e+5
    rho_3D_mp = tav_rho[index_3D_mp]*1e-7
    
    #-----------------------------Prepare SSM data-----------------------------#
    dic_amdl = read_adipls_model_Lv1.read_adipls_model(amdl_path=amdl_path, choice='Prho')

    M_star = dic_amdl['summary'][0]
    R_phot = dic_amdl['summary'][1]
    x_i = dic_amdl['x']
    arr_q = dic_amdl['A1'] * x_i**3
    
    # Get matching point location for 1D model, here x = r/R_phot
    y_mp_corr, x_im_init = get_1D_match_point_Lv0.get_1D_match_point(    pressure_3D=tav_Ptot, ym=dic_tav_3D['ym'],     pressure_1D=dic_amdl['P'], radius_1D=x_i,     mpoint_depth_in_3D=dic_match_info['y_mp'])
    
    #---------Locate the final interior and atmosphere matching point---------#
    index_im = np.max(np.argwhere(x_i<x_im_init))
    x_im = x_i[index_im]
    r_im = x_im*R_phot
    q_im = arr_q[index_im]
    Ptot_im = dic_amdl['P'][index_im]
    rho_im = dic_amdl['rho'][index_im]

    dic_amdl.update( {'index_im': index_im} )
    
    # Radius of the atmosphere matching point.
    r_am = r_im - ((2.0*r_im**2) / (G_const * q_im*M_star)) *     (Pther_3D_mp + Pturb_3D_mp - Ptot_im) / (rho_3D_mp + rho_im)

    # Final check.
    if r_am<=r_im: sys.exit(    'Error: atmosphere matching point is below interior matching point.')

    # Enclosed mass and gravitational acceleration at atmosphere matching point.
    m_am = q_im*M_star + 4.0*np.pi*r_im**2 * rho_im * (r_am - r_im)

    dic_AM_info = dict( {'r_am': r_am, 'm_am': m_am,     'r_im': r_im, 'm_im': q_im*M_star, 'M_star': M_star, 'R_phot': R_phot} )
    
    # Compute the radius and mass above atmosphere matching point.
    dic_mr = get_mr_above_AM_Lv1.get_mr_above_AM(    dic_AM_info=dic_AM_info, dic_tav_3D=dic_tav_3D, index_3D_mp=index_3D_mp,     P_choice=P_choice, plot=plot)
    
    # Output corrected mass and radius for 3D model only?
    if output_3D_mr_only: return dic_mr
    
    #---------------------Convert to amdl format---------------------#
    # Atmosphere part, from surface to atmosphere matching point.
    amdl_xa = dic_mr['x'][:index_3D_mp+1]
    amdl_A1a = dic_mr['q'][:index_3D_mp+1] / amdl_xa**3

    if corr_turb=='reduced_Gamma':
        amdl_A2a = ( (dic_mr['q'][:index_3D_mp+1] * tav_rho[:index_3D_mp+1]*1e-7) /         (tav_Gamma_ad[:index_3D_mp+1] * tav_Pther[:index_3D_mp+1]*1e+5 * amdl_xa) ) *         ( (G_const*M_star) / R_phot )
    
        amdl_A3a = tav_Gamma_ad[:index_3D_mp+1] *         (tav_Pther[:index_3D_mp+1]/tav_Ptot[:index_3D_mp+1])
        
    elif corr_turb=='Ptot_Gamma':
        # Pick a snapshot randomly. Data from this snapshot is only used as initial guess.
        dat_path = get_filename_Lv1.get_filename(        grid_name=grid_name, vmod=vmod, choice='.dat')[-1]
        
        # Gamma1(Ptot,rho)
        Gamma_new = get_Gamma_from_Ptot_Lv6.get_Gamma_from_Ptot(        grid_name=grid_name, vmod=vmod, dat_path=dat_path, one_snapshot=False,         num_ss=num_ss, pLav_dir=mean3D_dir, plot=plot, check=False)
        
        amdl_A2a = ( (dic_mr['q'][:index_3D_mp+1] * tav_rho[:index_3D_mp+1]*1e-7) /         (Gamma_new[:index_3D_mp+1] * tav_Ptot[:index_3D_mp+1]*1e+5 * amdl_xa) ) *         ( (G_const*M_star) / R_phot )
        
        amdl_A3a = Gamma_new[:index_3D_mp+1]
        
    else:
        # In all other cases, adopt the so-called gas Gamma assumption where the 
        # adiabatic index is not modified.
        amdl_A2a = ( (dic_mr['q'][:index_3D_mp+1] * tav_rho[:index_3D_mp+1]*1e-7) /         (tav_Gamma_ad[:index_3D_mp+1] * tav_Ptot[:index_3D_mp+1]*1e+5 * amdl_xa) ) *         ( (G_const*M_star) / R_phot )
    
        amdl_A3a = tav_Gamma_ad[:index_3D_mp+1]
    #end if
    
    amdl_A4a = tav_N2_div_g[:index_3D_mp+1]*1e-8 * (dic_mr['x'][:index_3D_mp+1]*R_phot)
    amdl_A5a = ( (4.0*np.pi * tav_rho[:index_3D_mp+1]*1e-7) / amdl_A1a ) *     (R_phot**3/M_star)

    dic_mod_atm = dict( {'index_am': index_3D_mp,     'x': amdl_xa, 'A1': amdl_A1a, 'A2': amdl_A2a,     'A3': amdl_A3a, 'A4': amdl_A4a, 'A5': amdl_A5a} )
    
    return dic_mod_atm, dic_amdl


# In[ ]:




