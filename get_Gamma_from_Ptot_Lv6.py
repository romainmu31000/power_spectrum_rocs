#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import matplotlib.pyplot as plt
import CEOStab, read_dat_Lv3, get_EOS_quan_Lv4, get_Pturb_Lv5, load_av_data_Lv1
import get_deltaP_nad_Lv0, get_deltarho_rho_Lv0


# In[2]:


def get_Gamma_from_Ptot(grid_name: str, vmod: str, dat_path: str, eos_path: str, one_snapshot: bool, num_ss=None, pLav_dir=None, plot=False, check=False):

    # Default font size in plot.
    plt.rc('font', size=12)
    
    # Internal energy per mass for inital guess.
    arr_em = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,     str_dir=dat_path, str_output='internal_energy_per_mass', noghost=True)
    hav_em = arr_em.mean(axis=(0,2))
    
    if one_snapshot:
        # Compute Gamma1 from one snapshot.
        arr_rho = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,         str_dir=dat_path, str_output='density', noghost=True)
        dic_P = get_EOS_quan_Lv4.get_EOS_quan(grid_name=grid_name, vmod=vmod,         dat_file_name=dat_path, output_Gamma=True)

        av_Pturb = get_Pturb_Lv5.get_Pturb(grid_name=grid_name, vmod=vmod,         dat_file_path=dat_path)
    
        av_rho = arr_rho.mean(axis=(0,2))
        av_Gamma = dic_P['Gamma_ad'].mean(axis=(0,2))
        av_Pther = dic_P['Pther'].mean(axis=(0,2))
        av_Ptot = av_Pther + av_Pturb
        
    else:
        # Compute Gamma1 from multiple snapshots using pseudo-Lagrangian averaged data.
        lst_quan = list(['ym', 'Pther', 'Pturb', 'rho', 'Gamma_ad', 'Ptot'])
        dic_pLav = load_av_data_Lv1.load_av_data(grid_name=grid_name,         data_dir=pLav_dir, num_ss=num_ss, lst_quan=lst_quan, tav=False)
        
        av_rho = dic_pLav['rho'].mean(axis=0)
        av_Gamma = dic_pLav['Gamma_ad'].mean(axis=0)
        av_Pther = dic_pLav['Pther'].mean(axis=0)
        av_Ptot = dic_pLav['Ptot'].mean(axis=0)
    
    #--------------Compute adiabatic index Gamma1 at Ptot and rho--------------#
    eos_file = CEOStab.CEOStab(tabfile=eos_path)
    # em(Ptot,rho)
    emp = eos_file.reverse_rhoetab_get_e(vari=av_Ptot*1e5, lnrho=np.log(av_rho*1e-7),     e_init=hav_em*1e12, vari_name='pressure') / 1e12
    # [dlnP/dlnrho]_{em}
    dlnP_dlnrho = eos_file.lookup_eos(np.log(av_rho*1e-7),     np.log(emp*1e12), 0, 2, linear=False)
    # [dlnP/dlnem]_{rho}
    dlnP_dlnepm = eos_file.lookup_eos(np.log(av_rho*1e-7),     np.log(emp*1e12), 0, 1, linear=False)
    
    # [dlnem/dlnrho]_{ss} = P/(rho*em)
    arr_temp = np.divide(av_Ptot, np.multiply(av_rho, emp))
    Gamma_new = dlnP_dlnrho + np.multiply(arr_temp, dlnP_dlnepm)
    
    # Plot gas Gamma1, reduced Gamma1 and Gamma1(Ptot,rho).
    if plot:
        plt.plot(np.log(av_Ptot), av_Gamma, 'b-', label=r'Gas $\Gamma$')
        plt.plot(np.log(av_Ptot), av_Gamma*av_Pther/av_Ptot, 'r-.',         label=r'Reduced $\Gamma$')
        plt.plot(np.log(av_Ptot), Gamma_new, 'g--', label=r'New $\Gamma$')
        plt.xlabel(r'$\ln P_{\rm tot}$', color='black')
        plt.xlim([-4,6])
        plt.legend()
        plt.show()
        plt.close()
    
    # Verify Gamma1 computed in this routine is reasonable by comparing
    # deltaP_tot and deltaP_nad + deltaP_ad
    if (not one_snapshot and check):
        # Lagrangian perturbation of total pressure as a function of time. 
        # deltaP_tot(t) = Ptot(t) - <Ptot>
        deltaP_tot = np.empty(dic_pLav['Ptot'].shape, dtype=float)
        for jj in range(num_ss): deltaP_tot[jj,:] = dic_pLav['Ptot'][jj,:] - av_Ptot
        
        # Total non-adiabatic pressure fluctuation as a function of time.
        deltaP_nad = get_deltaP_nad_Lv0.get_deltaP_nad(dic_pLav_3D=dic_pLav,         Fourier=False, pressure='Ptot', method='NSA09')
        
        # Adiabatic pressure fluctuation computed based on the new Gamma1.
        # deltaP_ad = Gamma1_new * (deltarho/rho) * <Ptot>
        deltarho_rho = get_deltarho_rho_Lv0.get_deltarho_rho(        rho=dic_pLav['rho'], Fourier=False)
        deltaP_adnew = np.empty(deltarho_rho.shape, dtype=float)
        deltaP_adgas = np.empty(deltarho_rho.shape, dtype=float)
        deltaP_adred = np.empty(deltarho_rho.shape, dtype=float)
        for jj in range(num_ss): 
            deltaP_adnew[jj,:] = Gamma_new * deltarho_rho[jj,:] * dic_pLav['Ptot'][jj,:]
            deltaP_adgas[jj,:] = av_Gamma * deltarho_rho[jj,:] * dic_pLav['Ptot'][jj,:]
            deltaP_adred[jj,:] = (av_Gamma*av_Pther/av_Ptot) *             deltarho_rho[jj,:] * dic_pLav['Ptot'][jj,:]
         
        # Compare deltaP_tot and deltaP_nad + deltaP_ad.
        residual_new = np.abs( deltaP_tot - (deltaP_nad+deltaP_adnew) )
        residual_gas = np.abs( deltaP_tot - (deltaP_nad+deltaP_adgas) )
        residual_red = np.abs( deltaP_tot - (deltaP_nad+deltaP_adred) )
        ym = dic_pLav['ym'].mean(axis=0)
        for ll in range(10,len(av_Ptot),10):
            plt.plot(deltaP_tot[::10,ll], 'b-', label=r'$\delta P_{\rm tot}$')
            plt.plot(residual_new[::10,ll], 'r-')
            plt.title('Layer ' + str(ll) + ',  y = ' + str(ym[ll]))
            plt.xlabel('Time in arbitrary unit', color='black')
            plt.legend()
            plt.show()
            plt.close()
            
            plt.plot(residual_gas[::10,ll], 'b-', label=r'Residual from gas $\Gamma_1$')
            plt.plot(residual_new[::10,ll], 'r-', label=r'Residual from new $\Gamma_1$')
            plt.plot(residual_red[::10,ll], 'g-', label=r'Residual from reduced $\Gamma_1$')
            plt.xlabel('Time in arbitrary unit', color='black')
            plt.legend()
            plt.show()
            plt.close()
        
    
    return Gamma_new


# \begin{equation}
# \Gamma_1 = \left(\frac{\partial\ln P}{\partial \ln\rho} \right)_{e_m} + 
# \frac{P}{\rho e_m} \left( \frac{\partial \ln P}{\partial \ln e_m} \right)_{\rho}
# \end{equation}

# In[ ]:




