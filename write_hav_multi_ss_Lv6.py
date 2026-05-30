#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os, gc
import numpy as np
import multiprocessing as mp
from scipy.interpolate import RectBivariateSpline
import stag_up_Lv0
import EOStab
import CEOStab
import smooth_boxcar_Lv0
import get_filename_Lv1
import read_meshfile_Lv2
import read_dat_Lv3
import write_Stagger_htav_hdf5_Lv0
import get_cmd_Lv0
import get_Pturb_Lv5
import get_tau_Lv5
import get_EOS_quan_Lv4
import get_kap_Lv4
import move_file_to_sub

# In[2]:


# Create vector class.
class vec(object):
    def __init__(self):
        self.x = 0
        self.y = 0
        self.z = 0


# In[3]:


def get_hav_single_ss(grid_name: str, vmod: str, dat_path: str, lst_opt_out: list, ym, index: int):
    
    dic_hav = dict()

    # Read the density and temperature from simulation.
    arr_rho, vec_p_den, arr_eden, arr_T, arr_em =     read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod, str_dir=dat_path,     str_output='all', noghost=False)
    # Exclude ghost layers for some datacubes
    arr_rho = arr_rho[:,5:-5,:]
    arr_T = arr_T[:,5:-5,:]
    arr_em = arr_em[:,5:-5,:]
    del arr_eden
    
    # Average at constant geometric depth.
    hav_rho = arr_rho.mean(axis=(0,2))
    hav_T = arr_T.mean(axis=(0,2))
    # Optional: internal energy per mass
    hav_em = arr_em.mean(axis=(0,2))
        
    # Optional: column mass density int rho(x,y,z) dy
    if ('cmd' in lst_opt_out): 
        arr_cmd = get_cmd_Lv0.get_cmd(rho=arr_rho, ym=ym)
        hav_cmd = arr_cmd.mean(axis=(0,2))
        del arr_cmd
    #end if
    
    # Optional: dlnT/dy
    if ('dlnTdy' in lst_opt_out): 
        dlnTdy = np.gradient(np.log(arr_T), ym, axis=1)
        hav_dlnTdy = dlnTdy.mean(axis=(0,2))
        del dlnTdy
    #end if
    
    del arr_T
    gc.collect()
    
    #----------------------------Averaging velocities----------------------------#
    # Obtain the cell centered momentum density. Ghost layers are included
    # in the stagger operation in order to be consistent with the code.
    vec_md = vec()
    vec_md.x = stag_up_Lv0.stag_up(vec_p_den.x, 'x')
    vec_md.y = stag_up_Lv0.stag_up(vec_p_den.y, 'y')
    vec_md.z = stag_up_Lv0.stag_up(vec_p_den.z, 'z')
    # Exclude ghost layers now.
    vec_md.x = vec_md.x[:,5:-5,:]
    vec_md.y = vec_md.y[:,5:-5,:]
    vec_md.z = vec_md.z[:,5:-5,:]
    
    # Density weighted mean velocity <rho*v>/<rho>
    hav_mdx = vec_md.x.mean(axis=(0,2))
    hav_mdy = vec_md.y.mean(axis=(0,2))
    hav_mdz = vec_md.z.mean(axis=(0,2))
    vec_rhowav_v = vec()
    vec_rhowav_v.x = hav_mdx / hav_rho
    vec_rhowav_v.y = hav_mdy / hav_rho
    vec_rhowav_v.z = hav_mdz / hav_rho
    
    # Velocities
    vec_v = vec()
    vec_v.x = vec_md.x / arr_rho
    vec_v.y = vec_md.y / arr_rho
    vec_v.z = vec_md.z / arr_rho
    
    # Simple horizontal average of vx, vy, vz.
    vec_havv = vec()
    vec_havv.x = vec_v.x.mean(axis=(0,2))
    vec_havv.y = vec_v.y.mean(axis=(0,2))
    vec_havv.z = vec_v.z.mean(axis=(0,2))
    
    # rms velocity in three directions, with the reference mean 
    # being the instantaneous horizontal average.
    vec_vrms = vec()
    vec_vrms.x = np.std(vec_v.x, axis=(0,2))
    vec_vrms.y = np.std(vec_v.y, axis=(0,2))
    vec_vrms.z = np.std(vec_v.z, axis=(0,2))
    
    # Optional: momentum fluxes
    if (not set(['pvx', 'pvy', 'pvz']).isdisjoint(lst_opt_out)):
        hav_pvx = np.mean(vec_md.x * vec_v.x, axis=(0,2))
        hav_pvy = np.mean(vec_md.y * vec_v.y, axis=(0,2))
        hav_pvz = np.mean(vec_md.z * vec_v.z, axis=(0,2))
    #end if
    
    del vec_p_den, vec_md
    gc.collect()
    
    #----------------------Thermodynamical quantities----------------------#
    # Get thermal pressure, adiabatic exponent, adiabatic temperautre gradient etc.
    # by calling external function.
    dic_EOS_quan = get_EOS_quan_Lv4.get_EOS_quan(grid_name=grid_name, vmod=vmod,     dat_path=dat_path, lst_opt_out=lst_opt_out)
    hav_Pther = dic_EOS_quan['Pther'].mean(axis=(0,2))
    hav_Gamma_ad = dic_EOS_quan['Gamma_ad'].mean(axis=(0,2))
    hav_grad_ad = dic_EOS_quan['grad_ad'].mean(axis=(0,2))
    # The temperature gradient is computed via dln<T>/dln<Pther>, along y axis.
    grad_T = np.gradient(np.log(hav_T), np.log(hav_Pther))
    
    # Average and store optional outputs from get_EOS_quan.
    for item in lst_opt_out:
        try:
            dic_hav.update( {item: dic_EOS_quan[item].mean(axis=(0,2))} )
        except KeyError:
            pass
        #end try
    #end for
    
    # Optional: dlnPther/dy
    if ('dlnPdy' in lst_opt_out):
        dlnPdy = np.gradient(np.log(dic_EOS_quan['Pther']), ym, axis=1)
        hav_dlnPdy = dlnPdy.mean(axis=(0,2))
        del dlnPdy
    #end if
    
    # Optional: N2/g 
    if ('N2_div_g' in lst_opt_out):
        # Calculate buoyancy frequency:
        # Load EOS file
        eos_path = dat_path
        while eos_path[-1]!='/' or eos_path==dat_path:
            eos_path=eos_path[:-1]
        eos_path = os.path.join(eos_path,'EOSrhoe.tab')
        eosfile = CEOStab.CEOStab(eos_path)
        # (dlnP_ther/dlne_m)_{rho}
        dlnPther_dlnem = eosfile.lookup_eos(np.log(hav_rho*1e-7),         np.log(hav_em*1e+12), 0, 1, linear=False)
        # (dlnT/dlne_m)_{rho}
        dlnT_dlnem = eosfile.lookup_eos(np.log(hav_rho*1e-7),         np.log(hav_em*1e+12), 2, 1, linear=False)
        # chi_rho = (dlnP/dlnrho)_{T}
        chirho = eosfile.lookup_eos(np.log(hav_rho*1e-7),         np.log(hav_em*1e+12), 0, 2, linear=False)
        # chi_T = (dlnP/dlnT)_{rho}
        chiT = dlnPther_dlnem / dlnT_dlnem
        
        # Super-adiabatic gradient, approaching to 0 as we move to interior. 
        super_ad = grad_T - hav_grad_ad
        # The reciprocal of thermal pressure scale height.
        recip_HP = np.gradient(np.log(hav_Pther), ym)
        # Stellar interior book Eq.5.35
        N2_div_g = recip_HP * (chiT/chirho) * (-super_ad)
        
        # Smooth the buoyancy frequency
        N2_div_g = smooth_boxcar_Lv0.smooth_boxcar(arr=N2_div_g, kernel_width=5)
    #end if
    
    # Optional: specific entropy
    if ('s' in lst_opt_out):
        # Load EOS file
        eos_path = dat_path
        while eos_path[-1]!='/' or eos_path==dat_path:
            eos_path=eos_path[:-1]
        eos_path = os.path.join(eos_path,'EOSrhoe.tab')
        dic_eos = EOStab.main(eos_path, False, True)
        # Interpolation 
        func_ss = RectBivariateSpline(x=dic_eos['lnrtb'], y=dic_eos['lnetb'],         z=dic_eos['tab'][-1,0,:,:], kx=3, ky=3)
        # Evaluate specific entropy for the datacube (simulation unit)
        arr_s = func_ss.ev(np.log(arr_rho*1e-7), np.log(arr_em*1e+12)) / 1e12
        hav_s = arr_s.mean(axis=(0,2))
        
        del arr_s
    #end if
    
    gc.collect()
    
    #------------------------------Fluxes (optional)------------------------------#
    # Vertical enthalpy flux: rho*h*vy = (rho*em + Pther)*vy
    if ('Fenty' in lst_opt_out):
        Fenty = (arr_rho * arr_em + dic_EOS_quan['Pther']) * vec_v.y
        hav_Fenty = Fenty.mean(axis=(0,2))
        del Fenty
    #end if
    
    # Vertical kinetic energy flux
    if ('Fkiny' in lst_opt_out):
        Fkiny = 0.5 * arr_rho * vec_v.y * (vec_v.x**2 + vec_v.y**2 + vec_v.z**2)
        hav_Fkiny = Fkiny.mean(axis=(0,2))
        del Fkiny
    #end if
    
    del dic_EOS_quan, vec_v, arr_em
    gc.collect()
    
    
    # Calculate the horizontally averaged turbulence pressure from its definition.
    hav_Pturb = get_Pturb_Lv5.get_Pturb(grid_name=grid_name, vmod=vmod,     dat_file_path=dat_path)
    
    # Calculate Rosseland optical depth for one snapshot, return a data cube.
    arr_taumin = np.zeros([arr_rho.shape[0],arr_rho.shape[2]], dtype=float)
    arr_tau = get_tau_Lv5.get_tau(grid_name=grid_name, vmod=vmod,     dat_path=dat_path, reference='Ross', arr_taumin=arr_taumin)
    hav_tau = arr_tau.mean(axis=(0,2))
    
    # Optional: Rosseland mean opacity
    if ('kapRoss' in lst_opt_out):
        arr_kap = get_kap_Lv4.get_kap(grid_name=grid_name, vmod=vmod,         dat_file_name=dat_path, reference='Ross', compute='kappa')
        hav_kap = arr_kap.mean(axis=(0,2))
    #end if
    
    #----------Store the horizontal averaged data into a dictionary----------#
    dic_hav.update( {'rho': hav_rho, 'T': hav_T,     'vx': vec_havv.x, 'vy': vec_havv.y, 'vz': vec_havv.z,     'vxrms': vec_vrms.x, 'vyrms': vec_vrms.y, 'vzrms': vec_vrms.z,     'vx_rho_weight': vec_rhowav_v.x, 'vy_rho_weight': vec_rhowav_v.y,     'vz_rho_weight': vec_rhowav_v.z,     'Pther': hav_Pther, 'Pturb': hav_Pturb, 'Ptot': hav_Pther + hav_Pturb,     'Gamma_ad': hav_Gamma_ad, 'grad_ad': hav_grad_ad, 'grad_T': grad_T,     'tauRoss': hav_tau} )
    
    if ('em' in lst_opt_out): dic_hav.update({'em': hav_em})
    if ('s' in lst_opt_out): dic_hav.update({'s': hav_s})
    if ('N2_div_g' in lst_opt_out): dic_hav.update({'N2_div_g': N2_div_g})
    if ('dlnTdy' in lst_opt_out): dic_hav.update({'dlnTdy': hav_dlnTdy})
    if ('dlnPdy' in lst_opt_out): dic_hav.update({'dlnPdy': hav_dlnPdy})
    if ('Fenty' in lst_opt_out): dic_hav.update({'Fenty': hav_Fenty})
    if ('Fkiny' in lst_opt_out): dic_hav.update({'Fkiny': hav_Fkiny})
    if ('px' in lst_opt_out): dic_hav.update({'px': hav_mdx})
    if ('py' in lst_opt_out): dic_hav.update({'py': hav_mdy})
    if ('pz' in lst_opt_out): dic_hav.update({'pz': hav_mdz})
    if ('pvx' in lst_opt_out): dic_hav.update({'pvx': hav_pvx})
    if ('pvy' in lst_opt_out): dic_hav.update({'pvy': hav_pvy})
    if ('pvz' in lst_opt_out): dic_hav.update({'pvz': hav_pvz})
    if ('cmd' in lst_opt_out): dic_hav.update({'cmd': hav_cmd})
    if ('kapRoss' in lst_opt_out): dic_hav.update({'kapRoss': hav_kap})

    return (index, dic_hav)


# In[4]:


# Main program 
# Input: 1. grid_name, vmod -- name and version of the model
# 2. num_ss -- number of snapshot considered
# 3. nc -- number of processors used for this program
# Optional: 4. lst_opt_out -- list of optional output quantities
# 5. write_hdf5 -- write averaged data in HDF5 format?
def write_hav_multi_ss(grid_name: str, vmod: str, num_ss: int, nc: int, lst_opt_out=list(), write_hdf5=False,dir_path = r'/mn/stornext/d21/RoCS/yixiaoz/stagger/sun',dir_save_path = r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/AMDL_file/'):

    # Find the path of .dat file first.
    lst_dat = sorted(os.listdir(dir_path))
    
    #------------------Initialize data structure------------------#
    # Determine the number of grid points in verticle direction.
    dic_coord = read_meshfile_Lv2.read_meshfile(grid_name=grid_name,vmod=vmod,msh_path=os.path.join(dir_path,grid_name+vmod+'.msh'))
    ny = dic_coord['ny']
    ym = dic_coord['y']

    # Initialize quantities to be stored.
    lst_quantity = list(['rho', 'T', 'tauRoss',     'Pther', 'Pturb', 'Ptot', 'Gamma_ad', 'grad_ad', 'grad_T',     'vx', 'vy', 'vz', 'vxrms', 'vyrms', 'vzrms',     'vx_rho_weight', 'vy_rho_weight', 'vz_rho_weight']) + lst_opt_out
    
    dic_data = dict()
    for quan in lst_quantity: dic_data.update({quan: np.empty([num_ss,ny], dtype=float)})
        
    result_list = list()
    # Specify number of cores used.
    pool = mp.Pool(processes=nc)
    # ii label file names.
    ii = 0
    #--------------------Parallel part--------------------#
    for names in lst_dat:
        # Print out file names.
        if names.endswith('.dat'):
            print('.dat file: ' + names)

            result_list.append( pool.apply_async(get_hav_single_ss,         args=(grid_name, vmod,dir_path + '/' + names, lst_quantity, ym, ii)) )

            ii = ii + 1
            # Loop control: make sure we do not exceed the size of the matrix.
            if ii >= num_ss: break
    #end for
    # Parallel part finished.
    pool.close()
    pool.join()
    #----------------Parallel part end----------------#
    
    # Retrieve the result.
    output = list()
    for ans in result_list: output.append(ans.get())
    # Make sure the sequence of snapshots are not changed.
    output.sort()
    
    del result_list, ans
    gc.collect()
    
    #---------------------Prepare output---------------------#
    # All data is stored in one dictionary.
    for ii in range(num_ss):
        # dic_temp contains all data of one snapshot.
        dic_temp = output[ii][1]
        # Separate data into different matrices.
        for quan in lst_quantity: dic_data[quan][ii,:] = dic_temp[quan]
    #end for
    
    # Output horizontal-averaged files. Do not perform time-average here.
    if write_hdf5:
        # Add vertical mesh to the output
        dic_data.update({'ym': ym})
        
        # Write a single HDF5 file contains all simple horizontal averaged data.
        h5f_path = os.path.join(os.getcwd(), grid_name + '_ss' + str(num_ss) + '_hav.hdf5')
        write_Stagger_htav_hdf5_Lv0.write_Stagger_htav_hdf5(h5f_path=h5f_path,         average_type='hav', lst_quan=lst_quantity+list(['ym']), dic_data=dic_data)
        
    else:
        # Produce files that contain rho, P, T, adiabatic exponent ... in each snapshot. 
        # Files are stored in current directory and named as 
        # grid_name + '_ss_' + physical quantity.
        dic_data.update({'ym': ym})
        move_file_to_sub.make_path(dir_save_path)
        for quan in lst_quantity:
            #file_sav_path = os.path.join(os.getcwd(), grid_name + '_ss_' + quan + '_hav.txt')
            file_sav_path = os.path.join(dir_save_path, grid_name + '_ss_' + quan + '_hav.txt')
            np.savetxt(file_sav_path, dic_data[quan])
            os.path.join(dir_save_path, grid_name + '_ss'+ str(num_ss)+'_ym.txt')
        np.savetxt(os.path.join(dir_save_path, grid_name + '_ss'+ str(num_ss)+'_ym.txt'), ym)
        #end for
    #end if
        
    return


# In[5]:


'''
import glo_para_Lv0, h5py

glo_para_Lv0.glo_para()
glo_para_Lv0.EXP = 'Ttau'
grid_name = 't5777g44m00'
vmod = '05'
num_ss = 4
nc = 2

write_hdf5 = True

lst_opt_out = list(['em', 'h', 's', 'cmd', 'kapRoss', \
                    'cP', 'cV', 'cs', \
                    'N2_div_g', 'demdrho_T', 'dPdrho_T', 'dPdT_rho', \
                    'dlnPdy', 'dlnTdy', \
                    'Fenty', 'Fkiny', \
                    'px', 'py', 'pz', 'pvx', 'pvy', 'pvz'])
'''


# In[6]:


#write_hav_multi_ss(grid_name=grid_name, vmod=vmod, num_ss=num_ss, \
#lst_opt_out=lst_opt_out, nc=nc, write_hdf5=write_hdf5)


# In[7]:


#h5f = h5py.File('t5777g44m00_ss4_hav.hdf5', 'r')
#h5f['hav'].keys()


# In[ ]: