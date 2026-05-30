#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os, gc
import numpy as np
import multiprocessing as mp
import get_filename_Lv1, read_meshfile_Lv2, read_dat_Lv3, write_Stagger_htav_hdf5_Lv0
import get_Pturb_Lv5, get_tau_Lv5, get_EOS_quan_Lv4, map_cmd_Lv1, stag_up_Lv0


# In[2]:


# Create vector class.
class vec(object):
    def __init__(self):
        self.x = 0
        self.y = 0
        self.z = 0


# In[3]:


# Map quantities in a single snapshot to pseudo-Lagrangian frame.
def get_pL_single_ss(grid_name: str, vmod: str, num_ss: int, dat_file_name: str, hav_file_name: str, arr_ym, g_surf: float, lst_opt_out: list, index: int):
    
    # Read the density and temperature from simulation.
    arr_rho = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,     str_dir=dat_file_name, str_output='density')
    # Average these quantities at constant geometric depth.
    hav_rho = arr_rho.mean(axis=(0,2))
    
    arr_T = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,     str_dir=dat_file_name, str_output='temperature')
    hav_T = arr_T.mean(axis=(0,2))
    # Delete large datacube to free some memory.
    del arr_T
    gc.collect()
    
    #------------If the list defined here has at least one element------------#
    #------------in common with lst_opt_out, run the script below------------#
    if (not set(['py', 'vx_rho_weight', 'vy_rho_weight', 'vz_rho_weight',     'vx', 'vy', 'vz']).isdisjoint(lst_opt_out)):
        # Momentum density in three directions.
        vec_pden = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,         str_dir=dat_file_name, str_output='momentum_density', noghost=False)
        # Obtain the cell centered momentum density. Ghost layers are included
        # in the stagger operation in order to be consistent with the code.
        vec_md = vec()
        vec_md.x = stag_up_Lv0.stag_up(vec_pden.x, 'x')
        vec_md.y = stag_up_Lv0.stag_up(vec_pden.y, 'y')
        vec_md.z = stag_up_Lv0.stag_up(vec_pden.z, 'z')
        # Exclude ghost layers now.
        vec_md.x = vec_md.x[:,5:-5,:]
        vec_md.y = vec_md.y[:,5:-5,:]
        vec_md.z = vec_md.z[:,5:-5,:]
        
        del vec_pden
        gc.collect()
        
        # Optional: horizontal-averaged momemtum density in vertical direction.
        if ('py' in lst_opt_out): hav_pden_y = vec_md.y.mean(axis=(0,2))
        
        # Optional: density weighted mean velocity <rho*v>/<rho>.
        if ('vx_rho_weight' in lst_opt_out) or ('vy_rho_weight' in lst_opt_out) or         ('vz_rho_weight' in lst_opt_out):
            vec_v_rho_weight = vec()
            vec_v_rho_weight.x = vec_md.x.mean(axis=(0,2)) / hav_rho
            vec_v_rho_weight.y = vec_md.y.mean(axis=(0,2)) / hav_rho
            vec_v_rho_weight.z = vec_md.z.mean(axis=(0,2)) / hav_rho
        #end if
        
        # Optional: simple horizontal average of vx, vy, vz.
        if ('vx' in lst_opt_out) or ('vy' in lst_opt_out) or ('vz' in lst_opt_out):
            vec_havv = vec()
            vec_havv.x = (vec_md.x / arr_rho).mean(axis=(0,2))
            vec_havv.y = (vec_md.y / arr_rho).mean(axis=(0,2))
            vec_havv.z = (vec_md.z / arr_rho).mean(axis=(0,2))
        #end if
        
        del vec_md
        gc.collect()
    #end if
    del arr_rho
    gc.collect()
    #------------------------------------------------------------------#
    
    # Optional: internal energy per mass
    if ('em' in lst_opt_out):
        arr_em = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,         str_dir=dat_file_name, str_output='internal_energy_per_mass')
        hav_em = arr_em.mean(axis=(0,2))
        del arr_em
        gc.collect()
    #end if
    
    # Calculate Rossepand optical depth for one snapshot, return a data cube.
    arr_tau = get_tau_Lv5.get_tau(grid_name=grid_name, vmod=vmod,     dat_path=dat_file_name, hav_path=hav_file_name, reference='Ross', g_surf=g_surf)
    hav_tau = arr_tau.mean(axis=(0,2))
    del arr_tau
    gc.collect()
    
    # Get thermal pressure, adiabatic exponent, adiabatic temperautre gradient 
    # and sound speed by calling external function.
    # Optional: gas pressure and electron number density.
    dic_EOS_info = get_EOS_quan_Lv4.get_EOS_quan(grid_name=grid_name, vmod=vmod,     dat_path=dat_file_name, lst_opt_out=lst_opt_out)
    hav_Pther = dic_EOS_info['Pther'].mean(axis=(0,2))
    hav_Gamma_ad = dic_EOS_info['Gamma_ad'].mean(axis=(0,2))
    hav_grad_ad = dic_EOS_info['grad_ad'].mean(axis=(0,2))
    hav_cs = dic_EOS_info['cs'].mean(axis=(0,2))
        
    # Calculate the horizontally averaged turbulence pressure from its definition.
    hav_Pturb = get_Pturb_Lv5.get_Pturb(grid_name=grid_name, vmod=vmod,     dat_file_path=dat_file_name)
    
    #------------Store the horizontal averaged data into a dictionary------------#
    dic_hav = dict({'rho': hav_rho, 'T': hav_T, 'ym': arr_ym,     'tauRoss': hav_tau, 'Pther': hav_Pther, 'Pturb': hav_Pturb,     'Gamma_ad': hav_Gamma_ad, 'grad_ad': hav_grad_ad, 'cs': hav_cs})
    
    if ('Pgas' in lst_opt_out): dic_hav.update({'Pgas':                                                 dic_EOS_info['Pgas'].mean(axis=(0,2))})
    if ('ne' in lst_opt_out): dic_hav.update({'ne': dic_EOS_info['ne'].mean(axis=(0,2))})
    if ('em' in lst_opt_out): dic_hav.update({'em': hav_em})
    
    if ('py' in lst_opt_out): dic_hav.update({'py': hav_pden_y})
    if ('vx_rho_weight' in lst_opt_out): dic_hav.update({'vx_rho_weight': vec_v_rho_weight.x})
    if ('vy_rho_weight' in lst_opt_out): dic_hav.update({'vy_rho_weight': vec_v_rho_weight.y})
    if ('vz_rho_weight' in lst_opt_out): dic_hav.update({'vz_rho_weight': vec_v_rho_weight.z})
    if ('vx' in lst_opt_out): dic_hav.update({'vx': vec_havv.x})
    if ('vy' in lst_opt_out): dic_hav.update({'vy': vec_havv.y})
    if ('vz' in lst_opt_out): dic_hav.update({'vz': vec_havv.z})
    
    # Delete the dictonary to free memory.
    del dic_EOS_info
    gc.collect()
    
    #--------------Map all quantities to pseudo-Lagrangian frame--------------#
    dic_pL = dict()
    for quan in dic_hav.keys():
        # Spline interpolation.
        if quan=='ym':
            arr_pL = map_cmd_Lv1.map_cmd(grid_name=grid_name, num_ss=num_ss,             frame='pseudo-Lagrangian', quantity='depth',             arr_rho=hav_rho, arr_ym=arr_ym, arr_f=dic_hav[quan], linear=False)
        elif (quan in list(['T', 'Gamma_ad', 'grad_ad', 'py',             'vx_rho_weight', 'vy_rho_weight', 'vz_rho_weight', 'vx', 'vy', 'vz'])):
            arr_pL = map_cmd_Lv1.map_cmd(grid_name=grid_name, num_ss=num_ss,             frame='pseudo-Lagrangian', quantity='others',             arr_rho=hav_rho, arr_ym=arr_ym, arr_f=dic_hav[quan], linear=False)
        else:
            arr_pL = np.exp( map_cmd_Lv1.map_cmd(grid_name=grid_name, num_ss=num_ss,             frame='pseudo-Lagrangian', quantity='others',             arr_rho=hav_rho, arr_ym=arr_ym, arr_f=np.log(dic_hav[quan]), linear=False) )
        #end if
        
        dic_pL.update({quan: arr_pL})
    #end for
    
    # Delete the dictionary to free memory.
    del dic_hav
    gc.collect()

    # Finally, add total pressure (in pseudo-L frame) into the dictionary.
    dic_pL.update({'Ptot': dic_pL['Pther'] + dic_pL['Pturb']})
    
    return (index, dic_pL)


# In[4]:


# Main program
# Input: 1. grid_name, vmod -- name and version of the model
# 2. num_ss -- number of snapshot considered
# 3. nc -- number of processors used for this program
# Optional: 4. g_surf -- surface gravity in simulation unit
# 5. lst_opt_out -- list containing additional output quantities
# 6. write_hdf5 -- if True, write horizontal- and time-averaged data to HDF5 file. 
# If False, write horizontal-averaged data to multiple text files.
# 7. tav_hdf5 -- do the time average for HDF5 file?
def map_pL_multi_ss(grid_name: str, vmod: str, num_ss: int, nc: int, g_surf=None, lst_opt_out=list(), write_hdf5=False, tav_hdf5=False):

    # Find the path of .dat file first.
    lst_dat = get_filename_Lv1.get_filename(grid_name=grid_name, vmod=vmod, choice='.dat')
    
    # If g_surf value not provided, find .hav file and read surface gravity from it.
    if g_surf is None:
        lst_hav = get_filename_Lv1.get_filename(        grid_name=grid_name, vmod=vmod, choice='.hav')
    
        # Check if .dat and .hav correspond to the same snapshot.
        if (lst_dat[-1][:-4]!=lst_hav[-1][:-4]):
            print('Error: ' + lst_dat[-1] + ' and ' + lst_hav[-1] +             ' does not correspond to the same snapshot!')
            return
        #end if
    else:
        lst_hav = list(['' for item in range(len(lst_dat))])
    #end if
        
    # Combine those file lists into one list 
    # (different files corresponds to one snapshot).
    zipped_lst = zip(lst_dat, lst_hav)
    
    # Number of grid points in verticle direction.
    dic_coord = read_meshfile_Lv2.read_meshfile(grid_name=grid_name, vmod=vmod)
    num_ny = dic_coord['ny']
    arr_ym = dic_coord['y']
    
    #------------------Initialize data structure------------------#
    # Initialize quantities to be stored, basic plus optional outputs.
    lst_quantity = list(['rho', 'T', 'ym', 'tauRoss',     'Pther', 'Pturb', 'Ptot', 'Gamma_ad', 'grad_ad', 'cs']) + lst_opt_out
    
    dic_data = dict()
    for quan in lst_quantity: dic_data.update({quan: np.empty([num_ss,num_ny], dtype=float)})
    
    lst_result = list()
    # Specify number of cores used.
    pool = mp.Pool(processes=nc)
    # ii label file names.
    ii = 0
    #--------------------------Parallel part--------------------------#
    for names in list(zipped_lst):
        # Print out file names.
        print('.dat file: ' + names[0])
        if g_surf is None: print('.hav file: ' + names[1])
        
        lst_result.append(pool.apply_async(get_pL_single_ss,         args=(grid_name, vmod, num_ss, names[0], names[1], arr_ym, g_surf, lst_opt_out, ii)))
        
        ii = ii + 1
        # Loop control: make sure we do not exceed the size of the matrix.
        if ii >= num_ss: break
    #end for
    
    # Parallel part finished.
    pool.close()
    pool.join()
    #~~~~~~~~~~~~~~~~~~~~~~~Parallel part end~~~~~~~~~~~~~~~~~~~~~~~#
    # Retrieve the result.
    output = list()
    for ans in lst_result: output.append(ans.get())
    
    # Make sure the sequence of snapshots are not changed.
    output.sort()
    
    del ans, lst_result
    gc.collect()
    
    #--------------------------Prepare output--------------------------#
    # All data is stored in one dictionary.
    for ii in range(num_ss):
        # dic_temp contains all data of one snapshot.
        dic_temp = output[ii][1]
        for quan in lst_quantity:
            # Separate data into different matrices.
            dic_data[quan][ii,:] = dic_temp[quan]
        #end for
    #end for
    
    if write_hdf5:
        dic_av = dict()
        for quan in dic_data.keys():
            # Time-average?
            if tav_hdf5:
                dic_av.update({quan: dic_data[quan].mean(axis=0)})
            else:
                dic_av.update({quan: dic_data[quan]})
            #end if
        #end for
        
        # Add reference column mass density to the output
        cmd_ref = np.exp( map_cmd_Lv1.get_reference_frame(        grid_name=grid_name, frame='pseudo-Lagrangian', num_ss=num_ss) )
        dic_av.update({'cmd': cmd_ref})
        
        # Write a single HDF5 file contains all horizontal- and time-averaged data.
        h5f_path = os.path.join(os.getcwd(), grid_name + '_ss' + str(num_ss) + '_pLav.hdf5')
        write_Stagger_htav_hdf5_Lv0.write_Stagger_htav_hdf5(h5f_path=h5f_path,         average_type='pLav', lst_quan=lst_quantity+list(['cmd']), dic_data=dic_av)
        
    else:
        # Produce text files that contain rho, P, T, adiabatic exponent ... 
        # in each snapshot. Files are stored in current directory and named as 
        # grid_name + '_ss_' + physical quantity.
        for quan in lst_quantity:
            file_sav_path = os.path.join(os.getcwd(),             grid_name + '_ss' + str(num_ss) + '_' + quan + '.txt')
            np.savetxt(file_sav_path, dic_data[quan])
        #end for
    #end if
    
    return


# In[7]:


'''
import glo_para_Lv0, h5py
glo_para_Lv0.glo_para()
glo_para_Lv0.EXP = 'Ttau'

lst_opt_out = list(['py', 'vx_rho_weight', 'vy_rho_weight', 'vz_rho_weight', \
'vx', 'vy', 'vz'])

map_pL_multi_ss(grid_name='t5777g44m00', vmod='05', num_ss=4, nc=2, \
lst_opt_out=lst_opt_out, write_hdf5=True, tav_hdf5=False)#, g_surf=2.75423
'''


# In[6]:


'''
h5f = h5py.File('t5777g44m00_ss4_pLav.hdf5', 'r')

lst_quantity = list(['rho', 'T', 'ym', 'tauRoss', \
'Pther', 'Pturb', 'Ptot', 'Gamma_ad', 'grad_ad', 'cs']) + lst_opt_out

for quan in lst_quantity+list(['cmd']):
    print(h5f['pLav/'+quan].attrs['name'])
    print(h5f['pLav/'+quan].attrs['unit'])
    print(h5f['pLav/'+quan][:].shape, '\n')
'''


# In[ ]:




