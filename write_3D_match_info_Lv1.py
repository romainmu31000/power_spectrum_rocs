#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os
import numpy as np
import pandas as pd
import get_3D_match_point_Lv0, load_av_data_Lv0


# In[2]:


# Write a txt file contains 3D data at patching point, to be used in patching or 
# provide information for 1D-3D coupling.
# Input: 1. lst_model -- a list contains model names.
# 2. hdf5_data -- the format of the averaged data; HDF5 or text?
# Optional: 3. lst_ss -- list of snapshot number of each 3D simulation in lst_model.
# 4. data_dir -- full path of the post-processed data.
# 5. match_path -- full path of the output file.
def write_3D_match_info(lst_model: list, hdf5_data: bool, av_choice: str, info_1D3D: bool, lst_ss='', data_dir='', match_path=''):
    
    lst_3D_quan = list(['ym', 'T', 'Pther', 'Pturb', 'Ptot', 'grad_ad'])
    if info_1D3D: lst_3D_quan.append('rho')
    
    # Check lst_ss input.
    if (lst_ss!='') and (len(lst_model)!=len(lst_ss)): 
        print('Error: Model list and list of snapshot number does not have the same size.')
        return
    #end if
    
    ii = 0
    for model_name in lst_model:
        # Set default path.
        if data_dir=='': data_dir = os.path.join(        os.environ['STAG_WORK'], 'Ttau', model_name, 'postp')
        
        if match_path=='': match_path = os.path.join(data_dir, 'match_info.txt')
        
        # Read averaged (post-processed) data.
        if hdf5_data:
            dic_tav_3D = load_av_data_Lv0.load_av_hdf5_data(grid_name=model_name,             data_dir=data_dir, lst_quan=lst_3D_quan, choice=av_choice, tav=True)
        else:
            num_ss = lst_ss[ii]
            dic_tav_3D = load_av_data_Lv0.load_av_data(grid_name=model_name,             data_dir=data_dir, num_ss=num_ss, lst_quan=lst_3D_quan,             choice=av_choice, tav=True)
        #end if
    
        # Get matching point location and corresponding temperature, pressure for one model.
        dic_match = get_3D_match_point_Lv0.get_3D_match_point(        model_name=model_name, dic_tav_3D=dic_tav_3D, info_1D3D=info_1D3D, plot=True)
        
        # Organize matching point data. Add data for 1D-3D coupling if necessary.
        data = {"Model": [model_name],
        "Match point index in 3D": ["{0: >#10d}".format(dic_match['index_mp'])],
        "Match point depth in 3D": ["{0: >#018.10e}".format(dic_match['y_mp']*1e+8)],
        "Temperature (cgs unit)": ["{0: >#018.10e}".format(dic_match['T_mp'])],
        "Turbulent pressure (cgs unit)":["{0: >#018.10e}".format(dic_match['Pturb_mp']*1e+5)]}
        if info_1D3D: data.update({        "Match point index for 1D-3D": ["{0: >#10d}".format(dic_match['index_m3d'])],
        "Pressure": ["{0: >#018.10e}".format(10**(dic_match['logP_m3D']+5))],
        "Temperature": ["{0: >#018.10e}".format(dic_match['T_m3d'])] })
        
        # TEST: csv file. Write the header if the file is empty.
        is_empty = (not os.path.exists(match_path)) or (os.path.getsize(match_path)==0)
        
        df = pd.DataFrame(data)
        df.to_csv(match_path, mode='a', header=is_empty, index=False)
        
        
        '''
        match_file = open(match_path,'w')
        match_file.write('Model: ' + model_name + '\n')
        match_file.write('Match point index in 3D: ')
        match_file.write("{0: >#10d}".format(dic_match_info['index_mp']) + '\n')
        match_file.write('Match point depth in 3D: ')
        match_file.write("{0: >#018.10e}".format(dic_match_info['y_mp']*1e+8) + '\n')
        match_file.write('Temperature (cgs unit): ')
        match_file.write("{0: >#018.10e}".format(dic_match_info['T_mp']) + '\n')
        match_file.write('Thermal pressure (cgs unit): ')
        match_file.write("{0: >#018.10e}".format(dic_match_info['Pther_mp']*1e+5) + '\n')
        match_file.write('Turbulent pressure (cgs unit): ')
        match_file.write("{0: >#018.10e}".format(dic_match_info['Pturb_mp']*1e+5) + '\n')
        match_file.write('\n')
        match_file.close()
        '''
        
        ii = ii + 1
    #end for
    
    print('File written in path \n' + match_path)
    return


# In[3]:


'''
lst_model = list(['t70g45p05'])
num_ss = 400
av_choice = 'hav'
info_1D3D = True
data_dir = os.environ['STAG_WORK'] + '/stagger-grid/t70g45p05/05/postp'
match_path = os.getcwd() + '/t70g45p05_ss' + str(num_ss) + '_match.csv'

write_3D_match_info(lst_model=lst_model, hdf5_data=True, av_choice=av_choice, \
info_1D3D=info_1D3D, data_dir=data_dir, match_path=match_path)
'''


# In[ ]:




