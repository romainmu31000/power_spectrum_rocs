
# coding: utf-8

# In[1]:

#!/usr/bin/env ipython


# In[2]:

import numpy as np


# In[3]:

def read_header(hav_file, num_line: int):
    
    if num_line not in range(2,19):
        print('Error: Header is line 2-18!')
        return 
    
    # Read one line.
    line = hav_file.readline()
    # Get rid of comma.
    newline = line.split(',')[0]
    # Read the name of variable and its value.
    name = newline.split()[0]
    if num_line in [2,3,6]:
        value = int(newline.split()[2])
    else:
        value = float(newline.split()[2])
    
    return {name: value}


# In[4]:

def read_data(hav_file, dic_header, num_var: int, noghost: bool):
    
    # Initialize arrays to store data.
    arr_count = np.empty(dic_header['ndep'], dtype=int)
    arr_data = np.empty([num_var, dic_header['ndep']], dtype=np.float)
    
    # This line consists symbols (names) of averaged quantities.
    line_datsym = hav_file.readline()
    line_datsym = line_datsym.split()

    # These loop reads averaged quantities throughout the simulation box.
    for ii in range(0,dic_header['ndep']):
        # Read one line then split it.
        line_data = hav_file.readline()
        line_data.split()
    
        # Assign data to different arrays.
        arr_count[ii] = int(line_data.split()[0])
        arr_data[:,ii] = [float(xx) for xx in line_data.split()[1:]]
        
    # Discard ghost layers?
    if noghost:
        arr_count = arr_count[dic_header['nghost']:(-dic_header['nghost'])]
        arr_data = arr_data[:,dic_header['nghost']:(-dic_header['nghost'])]
    
    # Return a list and two arrays that contain all information.
    return line_datsym, arr_count, arr_data


# In[5]:

def read_hav(hav_path: str, noghost=True, header_only=False, ifmhd=False):
    
    # Open the .hav file.
    hav_file = open(hav_path, 'r')

    # First line: &haverages
    line1 = hav_file.readline()

    # Lines 2-18 : Name of global quantities and their value.
    dic_header = dict()
    for ii in range(2,19):
        try:
            dic_header.update( read_header(hav_file, ii) )
        except:
            print('Warning: problems occured when reading line '             + str(ii) + ' in file \n', hav_path)

    # Line 19: /
    line19 = hav_file.readline()
    
    if header_only: return dic_header
    
    #-----------------header end, numerical data begin-----------------#

    # Set a dictionary to be filled with data.
    dic_havdata = dict()

    # Read chunk data, 8 quantities in total.
    line_datsym, arr_count, arr_data = read_data(hav_file, dic_header, 8, noghost)
    
    # Add them to 'dic_havdata'.
    dic_havdata.update( { line_datsym[0]: arr_count,     line_datsym[1]: arr_data[0,:], line_datsym[2]: arr_data[1,:],     line_datsym[3]: arr_data[2,:], line_datsym[4]: arr_data[3,:],     line_datsym[5]: arr_data[4,:], line_datsym[6]: arr_data[5,:],     line_datsym[7]: arr_data[6,:], line_datsym[8]: arr_data[7,:] } )

    # Read chunk data, 8 quantities in total.
    line_datsym, arr_count, arr_data = read_data(hav_file, dic_header, 8, noghost)
    dic_havdata.update( { line_datsym[0]: arr_count,     line_datsym[1]: arr_data[0,:], line_datsym[2]: arr_data[1,:],     line_datsym[3]: arr_data[2,:], line_datsym[4]: arr_data[3,:],     line_datsym[5]: arr_data[4,:], line_datsym[6]: arr_data[5,:],     line_datsym[7]: arr_data[6,:], line_datsym[8]: arr_data[7,:] } )

    # Read chunk data, 4 quantities in total.
    line_datsym, arr_count, arr_data = read_data(hav_file, dic_header, 4, noghost)
    dic_havdata.update( { line_datsym[0]: arr_count,     line_datsym[1]: arr_data[0,:], line_datsym[2]: arr_data[1,:],     line_datsym[3]: arr_data[2,:], line_datsym[4]: arr_data[3,:] } )

    # Read chunk data, 10 quantities in total.
    line_datsym, arr_count, arr_data = read_data(hav_file, dic_header, 10, noghost)
    dic_havdata.update( { line_datsym[0]: arr_count,     line_datsym[1]: arr_data[0,:], line_datsym[2]: arr_data[1,:],     line_datsym[3]: arr_data[2,:], line_datsym[4]: arr_data[3,:],     line_datsym[5]: arr_data[4,:], line_datsym[6]: arr_data[5,:],     line_datsym[7]: arr_data[6,:], line_datsym[8]: arr_data[7,:],     line_datsym[9]: arr_data[8,:], line_datsym[10]: arr_data[9,:] } )

    if ifmhd:
        # Read chunk data, 9 quantities in total.
        line_datsym, arr_count, arr_data = read_data(hav_file, dic_header, 9, noghost)
        dic_havdata.update( { line_datsym[0]: arr_count,     line_datsym[1]: arr_data[0,:], line_datsym[2]: arr_data[1,:],     line_datsym[3]: arr_data[2,:], line_datsym[4]: arr_data[3,:],     line_datsym[5]: arr_data[4,:], line_datsym[6]: arr_data[5,:],     line_datsym[7]: arr_data[6,:], line_datsym[8]: arr_data[7,:], line_datsym[9]: arr_data[8,:] } )

        # Read chunk data, 6 quantities in total.
        line_datsym, arr_count, arr_data = read_data(hav_file, dic_header, 6, noghost)
        dic_havdata.update( { line_datsym[0]: arr_count,     line_datsym[1]: arr_data[0,:], line_datsym[2]: arr_data[1,:],     line_datsym[3]: arr_data[2,:], line_datsym[4]: arr_data[3,:],     line_datsym[5]: arr_data[4,:], line_datsym[6]: arr_data[5,:] } )

    else:
        # Read chunk data, 8 quantities in total.
        line_datsym, arr_count, arr_data = read_data(hav_file, dic_header, 8, noghost)
        dic_havdata.update( { line_datsym[0]: arr_count,     line_datsym[1]: arr_data[0,:], line_datsym[2]: arr_data[1,:],     line_datsym[3]: arr_data[2,:], line_datsym[4]: arr_data[3,:],     line_datsym[5]: arr_data[4,:], line_datsym[6]: arr_data[5,:],     line_datsym[7]: arr_data[6,:], line_datsym[8]: arr_data[7,:] } )
    # Finish reading.
    hav_file.close()
    
    return dic_header, dic_havdata


# In[ ]:



