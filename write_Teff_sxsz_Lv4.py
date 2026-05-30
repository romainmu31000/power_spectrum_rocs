#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os
import numpy as np
import glo_para_Lv0, get_filename_Lv1, get_global_info_Lv2, get_simu_domain_Lv3


# In[2]:


def Teff_sxsz_single_mod(model_name: str, vmod: str, quiet=True):
    
    # Collect all .hav files.
    hav_path = get_filename_Lv1.get_filename(grid_name=model_name, vmod=vmod, choice='.hav')
    # Determine the number of snapshot we have.
    num_ss = len(hav_path)
        
    # Calculate the mean effective temperatue over num_ss snapshot.
    dic_Teff_g = get_global_info_Lv2.get_global_info(grid_name=model_name, vmod=vmod,     num_ss=num_ss, tav=True, plot=False)
    
    # Size of simulation box.
    dic_size = get_simu_domain_Lv3.get_simu_domain(grid_name=model_name, vmod=vmod,     noghost=True)
    
    if not quiet:
        # print out all results.
        print('Snapshot number: \n', num_ss)
        print('Teff: \n', dic_Teff_g['Teff'])
        print('g: \n', dic_Teff_g['g'])
        print('x size: \n', dic_size['x_size'])
        print('z size: \n', dic_size['z_size'])
    #end if
    
    return dic_Teff_g['Teff'], dic_Teff_g['g'], dic_size['size_x'], dic_size['size_z']


# In[3]:


def write_Teff_sxsz(FeH: str, vmod: str, grid_dir=''):
    
    glo_para_Lv0.glo_para()
    
    # Default path of the grid
    if grid_dir=='': grid_dir = os.path.join(os.environ['STAG_WORK'], 'Ttau')

    # Matrix to store the data
    mat_output = np.zeros([50,4], dtype=float)
    ii = 0
    for file_dir in os.listdir(grid_dir):
        # Find models with specified metallicity, for example, t__g__m00.
        if (file_dir.endswith(FeH) and file_dir.startswith('t')):
            try:
                model_name = file_dir
                # Path of the Stagger model, format may differ from case to case.
                glo_para_Lv0.DIRPATH = os.path.join(grid_dir, model_name, 'v'+vmod)
                mat_output[ii,:] = Teff_sxsz_single_mod(                model_name=model_name, vmod=vmod, quiet=True)
                ii = ii + 1
            except:
                pass
            #end try
        #end if
    #end for
    
    # Trim the matrix according to the number of model processed.
    mat_output = mat_output[:ii,:]
    
    # Write data into .txt file.
    file_path = os.path.join(os.environ['STAG_WORK'], 'Teff_sxsz_' + FeH + '.txt')
    str_header = "{:<13.9s}".format('Teff') + "{:<13.9s}".format('g') +     "{:<13.9s}".format('x size') + "{:<13.9s}".format('z size')
    np.savetxt(file_path, mat_output, fmt="%-12.5e", header=str_header)
    
    print('T_eff and box size info written in path \n' + file_path)
    return 


# In[5]:


#FeH = 'm00'
#vmod = '05'
#write_Teff_sxsz(FeH=FeH, vmod=vmod)


# In[ ]:




