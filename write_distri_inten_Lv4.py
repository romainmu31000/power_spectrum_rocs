#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os
import numpy as np
import matplotlib.pyplot as plt
from netCDF4 import Dataset
import get_filename_Lv1, read_dat_Lv3, read_scate_lineprof_Lv0


# In[2]:


# Read emergent intensity from multiple simulation snapshots, 
# then output the time-averaged value to a .txt file.
def write_tav_distri_bolo_inten(grid_name: str, vmod: str, num_ss: int, bin_ll: float, bin_ul: float, N_bin: int, plot=True, write=True):
    
    # Get the path for all .dat files
    lst_dat_path = get_filename_Lv1.get_filename(    grid_name=grid_name, vmod=vmod, choice='.dat')
    # Only the first num_ss snapshots are taken
    lst_dat_path = lst_dat_path[:num_ss]
    
    # Initialize zero array
    bin_count_all = np.zeros([num_ss,N_bin], dtype=float)
    ii = 0
    for dat_path in lst_dat_path:
        # Read emergent intensity for one snapshot
        print('Reading intensity from file', dat_path)        
        inten_single = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,         str_dir=dat_path, str_output='null', intensity=True)
        # I/<I>
        inten_norm = inten_single / inten_single.mean()
        
        # Histogram boundaries and count for I(x,z)/<I>
        bin_count, bin_bdry, _ = plt.hist(inten_norm.flatten(),         bins=np.linspace(bin_ll, bin_ul, N_bin+1), histtype=u'step', density=True)
        # Using bin_centers rather than edges
        bin_centers = 0.5 * (bin_bdry[1:] + bin_bdry[:-1])
        plt.close()

        bin_count_all[ii,:] = bin_count
        
        ii = ii + 1
    #end for
    
    # Get the time-averaged histogram
    tav_bin_count = bin_count_all.mean(axis=0)
    
    #------------------Plot time-averaged histogram?------------------#
    if plot:
        # Default font size.
        plt.rc('font', size=12)

        plt.plot(bin_centers, tav_bin_count, 'k-')
        plt.xlabel(r'$I / \langle I \rangle$')
        plt.ylabel('Density function')
        plt.xlim([bin_ll,bin_ul])
        plt.ylim([0,1.1*tav_bin_count.max()])
        plt.savefig('fig_' + grid_name + '_ss' + str(num_ss) + '_tav_distri_inten.pdf',         format='pdf', bbox_inches='tight')
        plt.show()
        plt.close()
    #end if
    
    #---------------------------Write data to file?---------------------------#
    if write:
        file_sav_path = os.path.join(os.getcwd(),         grid_name + '_ss' + str(num_ss) + '_tav_distri_inten.txt')
        
        mat_data = np.empty([N_bin,2], dtype=float)
        mat_data[:,0] = bin_centers
        mat_data[:,1] = tav_bin_count
        
        np.savetxt(file_sav_path, mat_data,         header='Bin centre value; time-averaged normaliszed count at this bin')
        print('File written in path: \n', file_sav_path)
    #end if
    
    return


# In[3]:


def write_distri_cont_inten(data_dir: str, file_name: str, out_path: str, ss_first: int, ss_final: int, bin_ll: float, bin_ul: float, N_bin: int):
    
    # Total number of simulation snapshot
    num_ss = int(ss_final - ss_first + 1)

    bin_count_all = np.zeros([num_ss,N_bin], dtype=float)
    ii = 0
    for ss in range(ss_first,ss_final+1):
        str_ss = "{:05d}".format(ss)

        # NetCDF file containing the intensity map at a given wavelength
        dic_scate = read_scate_lineprof_Lv0.read_scate_lineprof(        ncdf_path=os.path.join(data_dir, str_ss, file_name), ncdfxy=True)

        # Normalized continuum intensity: I/<I>
        norm_inten = dic_scate['prof_xy_cont'][0,:,:] /         dic_scate['prof_xy_cont'][0,:,:].mean()
        
        # Histogram boundaries and count for I/<I>
        bin_count, bin_bdry, _ = plt.hist(norm_inten.flatten(),         bins=np.linspace(bin_ll, bin_ul, N_bin+1), histtype=u'step', density=True)
        # Using bin_centers rather than edges
        bin_centers = 0.5 * (bin_bdry[1:] + bin_bdry[:-1])
        plt.close()

        bin_count_all[ii,:] = bin_count

        ii = ii + 1
    #end if
    
    #--------------------Write output NetCDF file--------------------#
    # Create a new NetCDF file.
    ncdf_distri = Dataset(out_path, 'w', format='NETCDF4_CLASSIC')
    # Write array dimension.
    ncdf_distri.createDimension('nsnapshot', num_ss)
    ncdf_distri.createDimension('nbin', N_bin)
    # Define variables.
    bin_ctr_id = ncdf_distri.createVariable('bin_center', 'f8', ('nbin',))
    inten_distri_id = ncdf_distri.createVariable('intensity_distribution',     'f8', ('nsnapshot','nbin'))
    # Write data.
    bin_ctr_id[:] = bin_centers
    inten_distri_id[:] = bin_count_all
    # Finish writing.
    ncdf_distri.close()
    
    print('Output NetCDF file written in path: \n', out_path)
    return


# In[8]:


#%config InlineBackend.figure_format ='retina'


# In[9]:


'''
grid_name = 'sun'
data_dir = os.path.join(os.environ['SCATE_WORK'], grid_name, 'inten')
file_name = '4504.50.ncdf'
output_path = 'test.ncdf'

ss_first = 2222
ss_final = 2222

bin_ll = 0.4
bin_ul = 1.8
N_bin = 40
'''


# In[10]:


#write_distri_cont_inten(data_dir=data_dir, file_name=file_name, out_path=output_path, \
#ss_first=ss_first, ss_final=ss_final, bin_ll=bin_ll, bin_ul=bin_ul, N_bin=N_bin)


# In[11]:


'''
grid_name = 'sun'
vmod = '02'
num_ss = 2

write_tav_distri_inten(grid_name=grid_name, vmod=vmod, num_ss=num_ss, \
bin_ll=0.4, bin_ul=1.6, N_bin=30)
'''


# In[ ]:




