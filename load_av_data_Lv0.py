#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os, sys, glob
import numpy as np
import h5py
import write_Stagger_htav_hdf5_Lv0


# In[2]:


# Load horizontal averaged data.
# Input: 1. name of grid.
# 2. full path of directory where the data is stored.
# 3. number of snapshot included.
# 4. list of physical quantities.
# 5. do time average or not?
# 6. What kind of horizontal average?
# 7. sampling frequency.
def load_av_data(grid_name: str, data_dir: str, num_ss: int, lst_quan: list, tav: bool, choice='hav', sampling=1):
            
    dic_av = dict()
    for quan in lst_quan:
        # Read data from txt file. Different kinds of horizontal average
        # hav -- simple average over geometric depth, pL -- pseudo-Lagrangian, 
        # isotau -- constant optical depth
        if choice=='pLav':
            file_path = os.path.join(data_dir,             grid_name + '_ss' + str(num_ss) + '_' + quan + '.txt')
        elif choice=='isotau':
            file_path = os.path.join(data_dir,             grid_name + '_ss' + str(num_ss) + '_' + quan + '_isotau.txt')
        elif choice=='hav':
            if quan != 'ym':
                file_path = os.path.join(data_dir,             grid_name + '_ss_' + quan + '_hav.txt')
                mat_ss_quan = np.loadtxt(file_path)
                # Take every snapshot or every other snapshot etc.
                mat_ss_quan = mat_ss_quan[:num_ss:sampling]
                
                # Time-average or not?
                if tav:
                    dic_av.update( {quan: np.mean(mat_ss_quan, axis=0)} )
                else:
                    dic_av.update( {quan: mat_ss_quan} )
            else:
                file_path = os.path.join(data_dir, grid_name  + '_ss' + str(num_ss) + '_ym.txt')
                mat_ss_quan = np.loadtxt(file_path)
                mat_ss_quan = mat_ss_quan[:num_ss:sampling]
                dic_av.update( {quan: mat_ss_quan} )
        else:
            print(choice, ' is not a supported choice.')
            return
        #end if
            

        #end if
    #end for
        
    return dic_av


# In[3]:


def load_av_hdf5_data(grid_name: str, data_dir: str, lst_quan: list, tav: bool, cut_ss=0, choice='pLav', simulation_unit=True):
    
    dic_info = write_Stagger_htav_hdf5_Lv0.get_info()
    
    # Find the full name of HDF5 file, starting with grid_name_ss end with {choice}.hdf5
    lst_file = glob.glob(f"{data_dir}/{grid_name}_ss*{choice}.hdf5")
    if bool(lst_file):
        file_path = lst_file[0]
        if len(lst_file)>1: 
            print('Wanring: more than one hdf5 file, using file')
            print(file_path)
        #end if
    else:
        sys.exit('Error: file ' + grid_name + '_ss*' + choice + '.hdf5  not found.')
    #end if
    
    # Open file
    h5f = h5py.File(file_path, 'r')
    
    dic_av = dict()
    for quan in lst_quan:
        temp = h5f[choice+'/'+quan][()]
        # Select the first cut_ss snapshots?
        if (cut_ss!=0):
            if (not (choice=='hav' and quan=='ym')): temp = temp[:cut_ss,:]
        #end if
        
        # Time-average or not?
        # Attention: the vertical mesh is a 1D array in case of hav data,
        # so no more operation. Similar for the optical depth in case of tauav data.
        if tav and (not (choice=='hav' and quan=='ym')) and         (not (choice=='tauRav' and quan=='tauRoss')): temp = temp.mean(axis=0)
             
        # Convert back to simulation unit?
        if simulation_unit: temp = temp / dic_info[quan]['convert_from_simu_to_cgs']
        
        dic_av.update( {quan: temp} )
    #end for
    
    h5f.close()
    
    return dic_av


# In[23]:


'''
import glo_para_Lv0

glo_para_Lv0.glo_para()

grid_name = 'sun'
vmod = '02'
#num_ss = 3600
tav = True
'''


# In[24]:


'''
import matplotlib.pyplot as plt

%config InlineBackend.figure_format ='retina'
# Default font size.
plt.rc('font', size=12)
'''


# In[25]:


'''
data_dir = os.path.join(glo_para_Lv0.STAG_DIR, 'sun', 'postp')
                        #'stagger-grid', 'mean', 'm20')

lst_quan = list(['ym', 'tauRoss', 'T', 'rho', 'Pther', 'Pturb', 'Ptot', \
'Gamma_ad', 'grad_ad', 's'])#'cs', 'ne', 'em'

#dic_tav_3D = load_av_data(grid_name=grid_name, data_dir=data_dir, \
#num_ss=num_ss, lst_quan=lst_quan, tav=tav)
dic_av = load_av_hdf5_data(grid_name=grid_name, data_dir=data_dir, \
lst_quan=lst_quan, tav=tav, choice='hav')
'''


# In[26]:


'''
plt.plot(dic_av['ym'], dic_av['s'], 'k--')
plt.xlabel(r'Geometric depth  [Mm]')
plt.ylabel('Specific entropy  [simulation unit]')
plt.show()
plt.close()
'''


# In[27]:


'''
for ss in range(dic_av['T'].shape[0]): plt.plot(\
np.log10(dic_av['tauRoss'][ss,:]), dic_av['T'][ss,:])
    
plt.xlim([-6,2])
plt.ylim([2500,8000])
plt.show()
plt.close()
'''


# In[ ]:




