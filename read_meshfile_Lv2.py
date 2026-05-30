#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import get_filename_Lv1


# In[2]:


# Read binary mesh file
def read_mshfile(msh_path: str, noghost: bool, choice=''):
    
    # Open the binary .msh file.
    msh_file = open(msh_path, mode='rb')
    
    # Note byte order, big endian
    dummy = np.fromfile(msh_file, dtype='>u4', count = 1)

    # This is the dimension info we want.
    num_nx, num_ny, num_nz = np.fromfile(msh_file, dtype='>i4', count = 3)
    
    dic_coord = dict({'nx': num_nx, 'ny': num_ny, 'nz': num_nz})
    # Exclude ghost-zones?
    if noghost: dic_coord['ny'] = num_ny - 10
    
    # If 'dimonly' is set when calling this function, only nx, ny and nz will be returned.
    if choice=='dimonly':
        msh_file.close()
        return dic_coord
    #end if
    
    # The default choice is to read both dimension and the geometric depth 
    # (i.e., the 'ym' variable).
    lst_dxm = list()
    lst_dxmdn = list()
    lst_xm = list()
    lst_xmdn = list()
    lst_dxidxup = list()
    lst_dxidxdn = list()
    arr_dim = list([num_nx, num_ny, num_nz])
    for ii in range(3):
        dummy = np.fromfile(msh_file, dtype='>u4', count=1)
        dummy = np.fromfile(msh_file, dtype='>u4', count=1)

        # Info. about x-direction.
        arr_dxm = np.fromfile(msh_file, dtype='>f4', count=arr_dim[ii])
        lst_dxm.append(arr_dxm)

        arr_dxmdn = np.fromfile(msh_file, dtype='>f4', count=arr_dim[ii])
        lst_dxmdn.append(arr_dxm)

        arr_xm = np.fromfile(msh_file, dtype='>f4', count=arr_dim[ii])
        lst_xm.append(arr_xm)

        arr_xmdn = np.fromfile(msh_file, dtype='>f4', count=arr_dim[ii])
        lst_xmdn.append(arr_xmdn)

        arr_dxidxup = np.fromfile(msh_file, dtype='>f4', count=arr_dim[ii])
        lst_dxidxup.append(arr_dxidxup)

        arr_dxidxdn = np.fromfile(msh_file, dtype='>f4', count=arr_dim[ii])
        lst_dxidxdn.append(arr_dxidxdn)
    #end for

    msh_file.close()

    # Exclude ghost-zones.
    if noghost:
        lst_xm[1] = lst_xm[1][5:-5]
        lst_xmdn[1] = lst_xmdn[1][5:-5]
    #end if

    # Dimension and coordinate
    dic_coord.update( {'x': lst_xm[0], 'y': lst_xm[1], 'z': lst_xm[2]} )
    
    # Output dimension, coordinate, and also staggered mesh.
    if choice=='detailed': 
        dic_coord.update( {'xdn': lst_xmdn[0], 'ydn': lst_xmdn[1], 'zdn': lst_xmdn[2]} )
    #end if
        
    return dic_coord


# In[3]:


# Read text mesh file.
def read_meshtxt(meshtxt_path: str, noghost=True):

    meshtxt_file = open(meshtxt_path, 'r')

    # The number of grid point in this direction.
    num_nx = int( np.fromfile(meshtxt_file, dtype='i4', count=1, sep=' ') )
    # Coordinate array.
    xm = np.fromfile(meshtxt_file, dtype='f8', count=num_nx, sep=' ')

    num_ny = int( np.fromfile(meshtxt_file, dtype='i4', count=1, sep=' ') )
    ym = np.fromfile(meshtxt_file, dtype='f8', count=num_ny, sep=' ')

    num_nz = int( np.fromfile(meshtxt_file, dtype='i4', count=1, sep=' ') )
    zm = np.fromfile(meshtxt_file, dtype='f8', count=num_nz, sep=' ')

    # Finish.
    meshtxt_file.close()

    # Exclude ghost zones?
    if noghost:
        dic_coord = dict( {'nx': num_nx, 'ny': num_ny-10, 'nz': num_nz,         'x': xm, 'y': ym[5:-5], 'z': zm} )
    else:
        dic_coord = dict( {'nx': num_nx, 'ny': num_ny, 'nz': num_nz,         'x': xm, 'y': ym, 'z': zm} )
        
    return dic_coord


# In[4]:


# Input: 1. grid_name and vmod -- name and version of grid.
# optional: 2. choice -- read control (dimonly/detailed), default is to read 
# dimension and coordinate.
# 3. noghost -- Exclude ghost-zone by default.
# 4. text_mesh -- read binary .msh by default.
# 4. msh_path -- path of .msh or .mshtxt file. If not provided, find the path using 
# function get_filename.
def read_meshfile(grid_name: str, vmod: str, choice='', noghost=True, text_mesh=False, msh_path=''):
    
    if (not text_mesh) and (msh_path==''):
        # Obtain the path of .msh file.
        lst_path = get_filename_Lv1.get_filename(        grid_name=grid_name, vmod=vmod, choice='.msh')
        
        if bool(lst_path):
            # Only the FIRST .msh is read.
            msh_path = lst_path[0]
        else:
            # If there is no .msh file in the working directory, try to find .mshtxt file.
            text_mesh = True
        #end if
    #end if
    
    if (text_mesh and (msh_path=='')):
        # Looking for text mesh file
        msh_path = get_filename_Lv1.get_filename(grid_name=grid_name, vmod=vmod, choice='.mshtxt')[0]
    #end if
    
    if (not text_mesh):
        dic_coord = read_mshfile(msh_path=msh_path, noghost=noghost, choice=choice)
    else:
        dic_coord = read_meshtxt(meshtxt_path=msh_path, noghost=noghost)
    #end if
    
    return dic_coord


# In[ ]:




