#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import CEOStab, get_filename_Lv1, read_dat_Lv3, glo_phys_const_Lv0
import os

# In[2]:


# This routine computes thermal pressure, adiabatic exponent, sound speed and 
# adiabatic temperature gradient. Other thermodynamic quantities are optional.
# Input: 1. grid_name and vmod -- name and version of the model
# 2. dat_path -- full path of the .dat file
# Optional: 3. lst_opt_out -- list of names for optional output.
# 4. noghost -- exclude ghost layers if True
# 5. text_mesh and meshtxt_path -- pass into read_dat, controls if text mesh file
# is read in.
def get_EOS_quan(grid_name: str, vmod: str, dat_path: str, lst_opt_out=list(), noghost=True, text_mesh=False, msh_path=''):
    
    # Read density, internal energy per mass, and temperature from .dat file
    arr_rho = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,     str_dir=dat_path, str_output='density', noghost=noghost,     text_mesh=text_mesh, msh_path=msh_path)
    arr_em = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,     str_dir=dat_path, str_output='internal_energy_per_mass', noghost=noghost,     text_mesh=text_mesh, msh_path=msh_path)
    arr_T = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,     str_dir=dat_path, str_output='temperature', noghost=noghost,     text_mesh=text_mesh, msh_path=msh_path)

    # Obtain the path of EOS table
    eos_path = dat_path
    while eos_path[-1]!='/' or eos_path==dat_path:
        eos_path=eos_path[:-1]
    eos_path = os.path.join(eos_path,'EOSrhoe.tab')
    # Open the EOS table and read it. Physical quantities in the table are in cgs units.
    eosfile = CEOStab.CEOStab(tabfile=eos_path)
    
    #----------------------Thermal pressure P_ther----------------------#
    # Bear in mind that density and internal energy per mass from the simulation
    # do not have cgs unit, so in order to get the correct thermal pressure, 
    # we must first convert it to cgs unit.
    ln_Pther = eosfile.lookup_eos(np.log(arr_rho*1e-7),     np.log(arr_em*1e+12), 0, 0, linear=False)
    # Attention: P_ther is in cgs unit, we should convert it back to simulation unit!
    Pther = np.exp(ln_Pther)/1e+5
    
    dic_result = dict( {'Pther': Pther} )
    
    #-------------------Calculate adiabatic exponents, adiabatic-------------------#
    #---------------------temperautre gradient and sound speed---------------------#
    # Gamma_1 = [dlnP_ther/dlnrho]_{epm} + 
    # [P_ther/(rho*epm)]*[dlnP_ther/dlnepm]_{rho}

    # [dlnP_ther/dlnrho]_{epm}
    dlnPther_dlnrho = eosfile.lookup_eos(np.log(arr_rho*1e-7),     np.log(arr_em*1e+12), 0, 2, linear=False)
    # [dlnP_ther/dlnepm]_{rho}
    dlnPther_dlnepm = eosfile.lookup_eos(np.log(arr_rho*1e-7),     np.log(arr_em*1e+12), 0, 1, linear=False)
    # [dlnepm/dlnrho]_{ss} = P_ther/(rho*epm)
    arr_temp = np.divide(Pther, np.multiply(arr_rho, arr_em))
    Gamma_ad = dlnPther_dlnrho + np.multiply(arr_temp, dlnPther_dlnepm)

    # Adiabatic sound speed.
    cs = np.sqrt( Gamma_ad * np.divide(Pther, arr_rho) )

    # grad_ad (computed from Gamma1 and Gamma3, defined in Cox 1968)
    # at every grid point.
    grad_ad = (Pther / (arr_rho*arr_em)) * dlnPther_dlnepm / Gamma_ad

    dic_result.update( {'Gamma_ad': Gamma_ad, 'cs': cs, 'grad_ad': grad_ad} )
    
    #------------------------------Optional outputs------------------------------#
    # Find electron number density by interpolating EOS table
    if ('ne' in lst_opt_out):
        # ATTENTION: ne is NOT converted to simulation unit in order to avoid overflow.
        ne = np.exp( eosfile.lookup_eos(np.log(arr_rho*1e-7),         np.log(arr_em*1e+12), 3, 0, linear=False) )
        
        dic_result.update({'ne': ne})
    #end if
    
    # Enthalpy per unit mass
    if ('h' in lst_opt_out): dic_result.update({'h': arr_em + Pther / arr_rho})
    
    #------------Specific heat capacity at constant volume/pressure------------#
    #--------------and other thermodynamic derivatives--------------#
    if (not set(['cV', 'demdrho_T', 'dPdrho_T', 'dPdT_rho', 'cP']).isdisjoint(lst_opt_out)):
        dlnT_dlnrho= eosfile.lookup_eos(np.log(arr_rho*1e-7),         np.log(arr_em*1e+12), 2, 2, linear=False)
        dlnT_dlnem = eosfile.lookup_eos(np.log(arr_rho*1e-7),         np.log(arr_em*1e+12), 2, 1, linear=False)
        
        # cV = (pe_m / pT)_rho
        cV = (arr_em / arr_T) / dlnT_dlnem
        # (pem/prho)_T
        demdrho_T= (arr_em / arr_rho) * (-dlnT_dlnrho / dlnT_dlnem)
        # (pP/prho)_T
        dPdrho_T = (Pther / arr_rho) *         (dlnPther_dlnrho - dlnPther_dlnepm * dlnT_dlnrho / dlnT_dlnem)
        # (pP/pT)_rho
        dPdT_rho = (Pther / arr_T) * (dlnPther_dlnepm / dlnT_dlnem)
        
        # cP = (ph/pT)_P
        # (1) calculate (prho/pe_m)_P
        drhodem_P = - (arr_rho / arr_em) * (dlnPther_dlnepm / dlnPther_dlnrho)
        # (2) calculate (pT/pe_m)_P
        dTdem_P = (arr_T / arr_em) *         (dlnT_dlnem - dlnPther_dlnepm * dlnT_dlnrho / dlnPther_dlnrho)
        # (3) cP
        cP = (1.0 - (Pther / (arr_rho*arr_rho)) * drhodem_P) / dTdem_P
        
        if ('cV' in lst_opt_out): dic_result.update({'cV': cV})
        if ('demdrho_T' in lst_opt_out): dic_result.update({'demdrho_T': demdrho_T})
        if ('dPdrho_T' in lst_opt_out): dic_result.update({'dPdrho_T': dPdrho_T})
        if ('dPdT_rho' in lst_opt_out): dic_result.update({'dPdT_rho': dPdT_rho})
        if ('cP' in lst_opt_out): dic_result.update({'cP': cP})
    #end if
    
    #----------------------Optional: gas pressure----------------------#
    if ('Pgas' in lst_opt_out):
        glo_phys_const_Lv0.glo_phys_const()
        
        # P_rad = (4*sigma/3c)*T^4, in simulation unit.
        Prad = ((4.0*glo_phys_const_Lv0.SB_CONST) /         (3.0*glo_phys_const_Lv0.C_LIGHT)) * arr_T**4 * 1e-5
        # P_gas = P_ther - P_rad
        Pgas = np.subtract(Pther, Prad)
        
        dic_result.update( {'Pgas': Pgas} )
    #end if
        
    return dic_result


# # Adiabatic temperature gradient
# Cox 1968 Eq. 9.93:
# \begin{equation}
# \Gamma_3 - 1 \equiv \left(\frac{d\ln T}{d\ln \rho}\right)_s = \frac{P}{\rho e_m}
# \left(\frac{\partial\ln P}{\partial\ln e_m}\right)_{\rho},
# \end{equation}
# where $P$ is thermal pressure and $e_m$ is internal energy per mass.
# \begin{equation}
# \nabla_{\rm ad} \equiv \left(\frac{d\ln T}{d\ln P}\right)_s
# = \frac{\Gamma_3 - 1}{\Gamma_1}
# \end{equation}

# # Enthalpy and specific heat capacity at constant pressure
# \begin{equation}
# h = e_m + \frac{P}{\rho}
# \end{equation}
# 
# \begin{align}
# c_P &= \left( \frac{\partial h}{\partial T} \right)_P 
# = \left( \frac{\partial e_m}{\partial T} \right)_P - 
# \frac{P}{\rho^2} \left( \frac{\partial \rho}{\partial T} \right)_P
# = \frac{1 - \frac{P}{\rho^2} \left( \frac{\partial \rho}{\partial e_m} \right)_P}{\left( \frac{\partial T}{\partial e_m} \right)_P}
# \end{align}
# where
# \begin{align}
# \left( \frac{\partial T}{\partial e_m} \right)_P &= 
# \left( \frac{\partial T}{\partial e_m} \right)_{\rho} - 
# \frac{ \left( \frac{\partial P}{\partial e_m} \right)_{\rho} \left( \frac{\partial T}{\partial \rho} \right)_{e_m} }{ \left( \frac{\partial P}{\partial \rho} \right)_{e_m} }
# \\
# \left( \frac{\partial \rho}{\partial e_m} \right)_P &=
# -\frac{ \left( \frac{\partial P}{\partial e_m} \right)_{\rho}}{ \left( \frac{\partial P}{\partial \rho} \right)_{e_m} }
# \end{align}

# # Specific heat capacity at constant volume
# \begin{align}
# c_V &= \left( \frac{\partial e_m}{\partial T} \right)_{\rho}
# \\
# c_V &= \frac{1}{\left( \frac{\partial T}{\partial e_m} \right)_{\rho}}
# \end{align}

# # Other thermodynamic derivatives
# \begin{align}
# \left( \frac{\partial e_m}{\partial \rho} \right)_T &= 
# -\frac{\left( \frac{\partial T}{\partial \rho} \right)_{e_m}}{\left( \frac{\partial T}{\partial e_m}\right)_{\rho}}
# \\
# \left( \frac{\partial P}{\partial \rho} \right)_T &= 
# \left( \frac{\partial P}{\partial \rho} \right)_{e_m} - 
# \frac{ \left( \frac{\partial P}{\partial e_m} \right)_{\rho} \left( \frac{\partial T}{\partial \rho} \right)_{e_m} }{ \left( \frac{\partial T}{\partial e_m} \right)_{\rho} }
# \\
# \left( \frac{\partial P}{\partial T} \right)_{\rho} &= 
# \frac{ \left( \frac{\partial P}{\partial e_m} \right)_{\rho} }{ \left( \frac{\partial T}{\partial e_m} \right)_{\rho} }
# \end{align}

# In[3]:


'''
import os

grid_name = 'sun'
vmod = '02'
dat_path = os.path.join(os.environ['STAG_WORK'], grid_name, 'sun02_00999.dat')
lst_opt_out = list(['ne', 'h', 'demdrho_T', 'dPdrho_T', 'dPdT_rho', 'cP', 'cV'])
'''


# In[4]:


#dic = get_EOS_quan(grid_name=grid_name, vmod=vmod, dat_path=dat_path, \
#lst_opt_out=lst_opt_out)


# In[ ]:




