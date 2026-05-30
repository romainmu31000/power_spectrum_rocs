#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os, sys, gc
import numpy as np
import multiprocessing as mp
from scipy import interpolate
import get_filename_Lv1, read_meshfile_Lv2, read_dat_Lv3, write_Stagger_htav_hdf5_Lv0
import get_cmd_Lv0, get_velocity_Lv4, get_EOS_quan_Lv4, get_tau_Lv5


# In[2]:


# Interpolate physical quantity and (the logarithm of)
# Rosseland mean optical depth to obtain a function f(tau_Ross).
def interp_isotau(log_ref_tau, arr_tau_1D, arr_1D, linear: bool):
            
    if linear:
        # Linear interpolation.
        return np.interp(log_ref_tau, arr_tau_1D, arr_1D)
    else:
        # Spline interpolation.
        func_f_tau = interpolate.splrep(arr_tau_1D, arr_1D, s=0)
        # Map the physical quantity into new tau_Ross scale.
        # When log_ref_tau is outside the reference optical depth scale, 
        # return the boundary value of f (don't extrapolate).
        return interpolate.splev(log_ref_tau, func_f_tau, der=0, ext=3)


# In[3]:


# For a single snapshot, average physical quantities on constant tau surface.
def get_tauav_single_ss(grid_name: str, vmod: str, dat_path: str, hav_path: str, reference: str, log_ref_tau, linear: bool, lst_opt_out: list, index: int):
    
    # Check input
    if (reference not in list(['Ross', '500'])):
        print('Error: reference = ' + reference + ' not supported.')
        print('Only accept Ross or 500 for reference optical depth scale.')
        sys.exit('Exit')
    #end if
    
    # Read coordinate.
    dic_coord = read_meshfile_Lv2.read_meshfile(grid_name=grid_name, vmod=vmod)
    nx = dic_coord['nx']
    nz = dic_coord['nz']
    ym = dic_coord['y']
    
    # Compute Rosseland mean optical depth, in simulation unit.
    arr_tau = get_tau_Lv5.get_tau(grid_name=grid_name, vmod=vmod,     dat_path=dat_path, hav_path=hav_path, reference=reference)
    logtau = np.log10(arr_tau)
    
    #--------------------Load the simulation data--------------------#
    # Compute pressure for this snapshot then map into tau frame.
    dic_EOS_info = get_EOS_quan_Lv4.get_EOS_quan(    grid_name=grid_name, vmod=vmod, dat_path=dat_path)
    
    dic_data = dict({'ym': ym,     'T': read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,     str_dir=dat_path, str_output='temperature'),     'Pther': dic_EOS_info['Pther']})
    
    # Velocity vector?
    if (not set(['vx', 'vy', 'vz']).isdisjoint(lst_opt_out)):
        velo = get_velocity_Lv4.get_velocity(grid_name=grid_name, vmod=vmod,         dat_file_path=dat_path)
    #end if
    
    # Density or column mass density?
    if ('rho' in lst_opt_out) or ('cmd' in lst_opt_out):
        arr_rho = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,         str_dir=dat_path, str_output='density')
        
        # Compute column mass density int rho(x,y,z) dy if necessary.
        if ('cmd' in lst_opt_out): arr_cmd = get_cmd_Lv0.get_cmd(rho=arr_rho, ym=ym)
    #end if
    
    if ('vx' in lst_opt_out): dic_data.update({'vx': velo.x})
    if ('vy' in lst_opt_out): dic_data.update({'vy': velo.y})
    if ('vz' in lst_opt_out): dic_data.update({'vz': velo.z})
        
    if ('rho' in lst_opt_out): dic_data.update({'rho': arr_rho})
    if ('cmd' in lst_opt_out): dic_data.update({'cmd': arr_cmd})
        
    # Rosseland optical depth? (only possible if reference='500')
    if ('tauRoss' in lst_opt_out) and (reference=='500'):
        dic_data.update( {'tauRoss': get_tau_Lv5.get_tau(grid_name=grid_name, vmod=vmod,         dat_path=dat_path, hav_path=hav_path, reference='Ross')} )
    #end if
    
    # Monochromatic optical depth at 500nm? (only possible if reference='Ross')
    if ('tau500' in lst_opt_out) and (reference=='Ross'):
        dic_data.update( {'tau500': get_tau_Lv5.get_tau(grid_name=grid_name, vmod=vmod,         dat_path=dat_path, hav_path=hav_path, reference='500')} )
    #end if
    
    # Free up memory
    try:
        del dic_EOS_info
        del velo
        del arr_rho
        del arr_cmd
        gc.collect()
    except NameError:
        pass
    #end try
    
    #---------------Map various quantities to optical depth frame---------------#
    # Define the returned quantities.
    dic_isotau = dict()
    for quan in dic_data.keys():
        dic_isotau.update({quan: np.empty([nx,len(log_ref_tau),nz], dtype=float)})
    #end for
    
    # Map 3D data into tau scale.
    for ii in range(nx):
        for kk in range(nz):
            for quan in dic_data.keys():
                if (quan=='ym'):
                    # Geometric depth
                    dic_isotau[quan][ii,:,kk] = interp_isotau(log_ref_tau=log_ref_tau,                     arr_tau_1D=logtau[ii,:,kk], arr_1D=dic_data['ym'], linear=linear)
            
                elif (quan in list(['vx', 'vy', 'vz'])):
                    # Velocities
                    dic_isotau[quan][ii,:,kk] = interp_isotau(log_ref_tau=log_ref_tau,                     arr_tau_1D=logtau[ii,:,kk], arr_1D=dic_data[quan][ii,:,kk], linear=linear)
            
                else:
                    # Temperature, thermal pressure, density ...
                    dic_isotau[quan][ii,:,kk] = np.exp(interp_isotau(log_ref_tau=log_ref_tau,                    arr_tau_1D=logtau[ii,:,kk], arr_1D=np.log(dic_data[quan][ii,:,kk]),                     linear=linear))
                #end if
            #end for
        #end for
    #end for
    
    del dic_data
    gc.collect()
    
    # Horizontally average datacubes over constant Rosseland mean optical depth.
    dic_tauav = dict()
    for quan in dic_isotau.keys():
        dic_tauav.update( {quan: dic_isotau[quan].mean(axis=(0,2))} )
        
        if quan in list(['vx', 'vy', 'vz']):
            # Root-mean-square of velocity fluctuation
            dic_tauav.update( {quan+'rms': np.std(dic_isotau[quan], axis=(0,2))} )
        #end if
    #end for
    
    # Print out the tau-scale used in this routine.
    if index==0: print('Reference logtau-scale: \n', log_ref_tau)
        
    return (index, dic_tauav)


# In[4]:


# Main program
# Input: 1. grid_name and vmod -- name and version of the model
# 2. num_ss -- number of snapshot
# 3. nc -- number of cores used in this program
# 4. linear -- linear interpolation when mapping to the isotau frame?
# 5. reference -- tauRoss or tau500?
# 6. case -- specify how to construct the reference optical depth scale.
# 7. lst_opt_out -- list contatins the names of optional output quantities.
def map_isotau_av_multi_ss(grid_name: str, vmod: str, num_ss: int, nc: int, linear: bool, reference='Ross', case='limitedtau', log_taumin=-5.0, log_taumax=5.0, num_tau=251, lst_opt_out=list(), write_hdf5=True, tav_hdf5=False):
    
    # Construct the reference log10(tau) scale.
    if case=='limitedtau':
        log_ref_tau = np.linspace(log_taumin, log_taumax, num_tau)
    elif case=='limitedtau_with_surf':
        # Add tau = 2/3 to reference scale.
        log_ref_temp = np.append(        np.linspace(log_taumin, log_taumax, num_tau-1), np.log10(2.0/3.0))
        log_ref_tau = np.sort(log_ref_temp)
    else:
        sys.exit('case =' + case + ' is not supported in this routine.')
    #end if
    
    # Find the path of .dat and .hav files.
    lst_datname = get_filename_Lv1.get_filename(    grid_name=grid_name, vmod=vmod, choice='.dat')
    lst_havname = get_filename_Lv1.get_filename(    grid_name=grid_name, vmod=vmod, choice='.hav')

    # Check file names
    if (lst_datname[-1][:-4]!=lst_havname[-1][:-4]):
        sys.exit("Error: .hav and .dat file don't match up!")
    #end if
    
    # Combine those file lists into one list 
    # (different files corresponds to same snapshot).
    zipped_lst = zip(lst_datname, lst_havname)
    
    # Initialize quantities to be stored, will always output temperature, pressure 
    # and geometric depth averaged over constant tau surface.  
    lst_quantity = list(['T', 'Pther', 'ym']) + lst_opt_out
    dic_data = dict()
    for quan in lst_quantity:
        dic_data.update( {quan: np.empty([num_ss,num_tau], dtype=float)} )
    
    #--------------------------Parallel part start--------------------------#
    result_list = list()
    # Specify number of cores used.
    pool = mp.Pool(processes=nc)
    # ii label file names.
    ii = 0
    for names in list(zipped_lst):
        # Print out file names.
        print('.dat file: ' + names[0])
        print('.hav file: ' + names[1])
    
        # Call function 'get_tauav_single_ss'
        result_list.append( pool.apply_async(get_tauav_single_ss,         args=(grid_name, vmod, names[0], names[1], reference, log_ref_tau,         linear, lst_opt_out, ii)) )
    
        ii = ii + 1
        # Loop control: make sure we do not exceed the size of the matrix.
        if ii >= num_ss: break
    #end for
    
    pool.close()
    pool.join()
    #------------------------Parallel part finished------------------------#
    
    # Retrieve the result.
    output = list()
    for ans in result_list: output.append(ans.get())
    # Make sure the sequence of snapshots are not changed.
    output.sort()
    
    del ans, result_list
    gc.collect()
    
    #----------------------------Prepare output----------------------------#
    # All data is stored in one dictionary.
    for ii in range(num_ss):
        # dic_temp contains all data of one snapshot.
        dic_temp = output[ii][1]
        for quan in lst_quantity:
            # Separate data into different matrices.
            dic_data[quan][ii,:] = dic_temp[quan]
        #end for
    #end for
    
    del dic_temp, output
    gc.collect()
    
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
        # Add reference tau scale 
        lst_quantity = lst_quantity + list(['tau'+reference])
        dic_av.update({'tau'+reference: 10.0**log_ref_tau})
        
        if (reference=='Ross'):
            average_type = 'tauRav'
        elif (reference=='500'):
            average_type = 'tau5av'
        #end if
        
        # Write a single HDF5 file contains all constant optical depth averaged data.
        h5f_path = os.path.join(os.getcwd(),         grid_name + '_ss' + str(num_ss) + '_' + average_type + '.hdf5')
        write_Stagger_htav_hdf5_Lv0.write_Stagger_htav_hdf5(h5f_path=h5f_path,         average_type=average_type, lst_quan=lst_quantity, dic_data=dic_av)
        
    else:
        # Produce .txt files that contain quantities in iso-tau frame 
        # in each snapshot. Files are stored in current directory and named like 
        # grid_name + snapshot number + physical quantity.
        for quan in lst_quantity:
            file_sav_path = os.path.join(os.getcwd(),             grid_name + '_ss' + str(num_ss) + '_' + quan + '_isotau.txt')
            np.savetxt(file_sav_path, dic_data[quan])
        #end for
    #end if
        
    return


# In[5]:


'''
import glo_para_Lv0

glo_para_Lv0.glo_para()

grid_name = 't5777g44m00'
vmod = '05'
glo_para_Lv0.DIRPATH = os.path.join(os.environ['STAG_WORK'], 'Ttau', grid_name)

reference = 'Ross'
lst_opt_out = list(['rho', 'cmd', 'tau500', 'vx', 'vy', 'vz'])
'''


# In[6]:


#map_isotau_av_multi_ss(grid_name=grid_name, vmod=vmod, num_ss=4, nc=2, linear=False, \
#reference=reference, log_taumin=-5.0, log_taumax=5.0, num_tau=201, \
#lst_opt_out=lst_opt_out, write_hdf5=True, tav_hdf5=False)


# In[7]:


'''
import h5py

av_type = 'tauRav'
h5f = h5py.File('t5777g44m00_ss4_' + av_type + '.hdf5', 'r')
lst_quantity = list(['T', 'Pther', 'ym', 'tauRoss']) + lst_opt_out

for quan in lst_quantity+list(['cmd']):
    print(h5f[av_type+'/'+quan].attrs['name'])
    print(h5f[av_type+'/'+quan].attrs['unit'])
    print(h5f[av_type+'/'+quan][:].shape, '\n')
#end for
h5f.close()
'''


# In[ ]:




