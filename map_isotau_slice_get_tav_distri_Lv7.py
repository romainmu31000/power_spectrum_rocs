#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os, sys, gc
import numpy as np
import multiprocessing as mp
import matplotlib.pyplot as plt
import map_isotau_Lv6, get_filename_Lv1, read_meshfile_Lv2


# In[2]:


# For a single snapshot, obtain a horizontal slice of physical quantities at tau_surf.
# tau_surf could be 2/3 or 1.
# Currectly support vertical and horizontal velocity.
def get_isotau_slice_single_ss(grid_name: str, vmod: str, tau_surf: float, dat_path: str, hav_path: str, index: int):
    
    # Map velocities into tau scale
    if (tau_surf==1.0):
        log_ref_tau, dic_v = map_isotau_Lv6.map_isotau(        grid_name=grid_name, vmod=vmod, quantity='velocity',         dat_path=dat_path, hav_path=hav_path, case='limitedtau',         log_taumin=-5.0, log_taumax=0, num_tau=2, linear=True)
        
    else:
        log_ref_tau, dic_v = map_isotau_Lv6.map_isotau(        grid_name=grid_name, vmod=vmod, quantity='velocity',         dat_path=dat_path, hav_path=hav_path, case='limitedtau_with_surf',         log_taumin=-5.0, log_taumax=5.0, num_tau=3, linear=True)
    #end if
    
    # Extract the horizontal slice at optical surface.
    vy_surf = dic_v['vy'][:,1,:]
    # Horizontal velocity vh = sqrt(vx^2 + vz^2)
    vh_surf = np.sqrt(dic_v['vx'][:,1,:]**2 + dic_v['vz'][:,1,:]**2)
    
    # Print out the tau-scale used in this routine.
    if index==0: print('Reference logtau-scale: \n', log_ref_tau)
        
    return (index, dict( {'vy': vy_surf, 'vh': vh_surf} ))


# In[3]:


# Main program:
# Map physical quantites (currently only velocities) into iso-tau frame, 
# extract the horiontal slice at tau_surf (2/3 or 1), and get the distribution of the slice.
def map_isotau_slice_get_tav_distri(grid_name: str, vmod: str, num_ss: int, nc: int, bin_ll: dict, bin_ul: dict, N_bin: dict, tau_surf=1.0, plot=True, write=True):
    
    # Find the path of .dat and .hav files first.
    lst_datname = get_filename_Lv1.get_filename(    grid_name=grid_name, vmod=vmod, choice='.dat')
    lst_havname = get_filename_Lv1.get_filename(    grid_name=grid_name, vmod=vmod, choice='.hav')

    # Check
    if (lst_datname[-1][:-4]!=lst_havname[-1][:-4]):
        sys.exit("Error: .hav and .dat file don't match up!")
    #end if

    # Combine those file lists into one list 
    # (different files corresponds to same snapshot).
    zipped_lst = zip(lst_datname, lst_havname)
    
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
    
        # Call function 'get_isotau_slice_single_ss'
        result_list.append( pool.apply_async(get_isotau_slice_single_ss,         args=(grid_name, vmod, tau_surf, names[0], names[1], ii)) )
    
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
    
    del result_list, ans
    gc.collect()
    
    #----------------------------Prepare output----------------------------#
    # Define quantities to be stored.
    lst_quantity = list(['vy', 'vh'])
    # The normalized count at each bin for every snapshot.
    dic_bin_count = dict()
    dic_bin_center= dict()
    for quan in lst_quantity: 
        dic_bin_count.update({quan: np.zeros([num_ss,N_bin[quan]], dtype=float)})
        dic_bin_center.update({quan: None})
    #end for
        
    # Loop over snapshots
    for ii in range(num_ss):
        # dic_temp contains all data of one snapshot.
        dic_temp = output[ii][1]
        # At each snapshot, get the distribution for variables listed in lst_quantity
        for quan in lst_quantity:
            arr_bins = np.linspace(bin_ll[quan], bin_ul[quan], N_bin[quan]+1)
            
            bin_count, bin_bdry, _ = plt.hist(dic_temp[quan].flatten(),             bins=arr_bins, histtype=u'step', density=True)
            plt.close()
            
            # Using bin centers rather than edges
            dic_bin_center[quan] = 0.5 * (bin_bdry[1:] + bin_bdry[:-1])
            dic_bin_count[quan][ii,:] = bin_count
            # Save vertical velocity for the last snapshot.
            if (ii==num_ss-1) and (quan=='vy'):
                print('Save vertical velocity for snapshot \n', lst_datname[-1])
                vy_last_ss = dic_temp[quan]
            #end if
        #end for
    #end for
    
    # Get the time-averaged distribution for vertical velocity.
    dic_tav_distri = dict()
    for quan in lst_quantity: dic_tav_distri.update({ quan: np.stack(    (dic_bin_center[quan], dic_bin_count[quan].mean(axis=0)), axis=1) })
    
    del dic_temp
    gc.collect()
    
    #-----------------------------Make plots ot not?-----------------------------#
    if plot:
        # Default font size.
        plt.rc('font', size=12)
        
        # 1. Plot a histogram showing the time-averaged distribution of 
        # vertical velocity near the photosphere.
        plt.plot(dic_tav_distri['vy'][:,0], dic_tav_distri['vy'][:,1], 'k-')
        plt.xlabel('Vertical velocity')
        plt.ylabel('Density function')
        plt.xlim([bin_ll['vy'],bin_ul['vy']])
        plt.ylim([0,1.1*dic_tav_distri['vy'][:,1].max()])
        plt.savefig('fig_' + grid_name + '_ss' + str(num_ss) + '_tav_distri_vy.pdf',         format='pdf', bbox_inches='tight')
        plt.show()
        plt.close()
        
        # 2. 2D vertical velocity image.
        # Read coordinate data.
        dic_coord = read_meshfile_Lv2.read_meshfile(grid_name=grid_name, vmod=vmod)
        
        # Horizontal axes
        XX, ZZ = np.meshgrid(dic_coord['x'], dic_coord['z'])
        # Unit: km/s
        vy_slice = vy_last_ss*10.0
        
        plt.figure()
        if grid_name=='sun':
            vmin = -7
            vmax = 7
        else:
            vmin = np.min(vy_slice)
            vmax = np.max(vy_slice)
        #end if
        plt.pcolor(ZZ, XX, vy_slice, cmap='bwr', vmin=vmin, vmax=vmax)
        cbar = plt.colorbar()
        cbar.set_label(r'$v_y(\tau_{\rm R,surf})$  [km/s]')
        plt.xlabel('z  [Mm]', color='black')
        plt.ylabel('x  [Mm]', color='black')
        plt.savefig('fig_' + grid_name + '_vyslice_surf.png',         format='png', bbox_inches='tight', dpi=600)
        plt.show()
        plt.close()   
    #end if
    
    #--------Produce .txt files that contain the time-averaged distribution of--------#
    #----------------physical quantities in the iso-tau frame?----------------#
    if write:
        for quan in lst_quantity:
            file_sav_path = os.path.join(os.getcwd(),             grid_name + '_ss' + str(num_ss) + '_tav_distri_' + quan + '.txt')
            
            np.savetxt(file_sav_path, dic_tav_distri[quan], header=            'Bin-center value; normalized count of '+quan+' at tau=' + str(tau_surf))
            print('File written in path: \n', file_sav_path)
        #end if
    #end if
        
    return


# In[4]:


#%config InlineBackend.figure_format ='retina'


# In[5]:


'''
import glo_para_Lv0

glo_para_Lv0.glo_para()

grid_name = 't62g43m00' #'t5777g44m00'
vmod = '04'#'05'
glo_para_Lv0.DIRPATH = os.path.join(os.environ['STAG_WORK'], 'newgrid', grid_name, vmod)
#os.path.join(os.environ['STAG_WORK'], 'Ttau', grid_name)
num_ss = 1
nc = 1

bin_ll = dict({'vy': -1.0, 'vh': 0.0})
bin_ul = dict({'vy': 1.0,  'vh': 1.5})
N_bin  = dict({'vy': 30, 'vh': 30})
'''


# In[6]:


#map_isotau_slice_get_tav_distri(grid_name=grid_name, vmod=vmod, num_ss=num_ss, nc=nc, \
#bin_ll=bin_ll, bin_ul=bin_ul, N_bin=N_bin)


# In[7]:


# horizontal velocity: 
# sun: 0-1
# t45g46m00: 0-0.5
# t62g43m00: 0-1.2


# In[ ]:




