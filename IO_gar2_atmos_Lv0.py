#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np


# In[2]:


def read_gar2_atmos(gar2_atmos_path: str):

    # Open mean 3D atmosphere file, read text file
    atmos_file = open(gar2_atmos_path, 'r')

    # First line: [Fe/H]; number of <3D> model included; 
    # number of vertical point for each model;
    line1 = atmos_file.readline()
    FeH, Nsim, Nmesh = line1.split()
    FeH = float(FeH)
    Nsim = int(Nsim)
    Nmesh = int(Nmesh)

    # Second line: scaled pressure log(P/P_DIP)
    logPp = np.fromfile(atmos_file, dtype=float, count=Nmesh, sep=' ')

    # logTeff; logg; logP and logT at the location of density inflection;
    # scaled temperature log(T/T_DIP) for each model
    logTeff = np.empty(Nsim, dtype=float)
    logg = np.empty(Nsim, dtype=float)
    logP_dip = np.empty(Nsim, dtype=float)
    logT_dip = np.empty(Nsim, dtype=float)
    logTp = np.empty([Nsim,Nmesh], dtype=float)

    temp = np.empty(4+Nmesh, dtype=float)
    for mm in range(Nsim):
        temp = np.fromfile(atmos_file, dtype=float, count=4+Nmesh, sep=' ')
        logTeff[mm], logg[mm], logP_dip[mm], logT_dip[mm] = temp[:4]
        logTp[mm,:] = temp[4:]
    #end for

    atmos_file.close()
    
    return dict({'FeH': FeH, 'Nsim': Nsim, 'Nmesh': Nmesh, 'logPp': logPp,     'logTeff': logTeff, 'logg': logg, 'logP_dip': logP_dip, 'logT_dip': logT_dip,     'logTp': logTp})


# In[3]:


#import os
#gar2_atmos_path = os.path.join(os.environ['COMP_DIR'], 'GARSTEC', 'garstec', 'ATMOS', \
#'stagger-3d', 'STP250.tab')

#dic_data = read_gar2_atmos(gar2_atmos_path=gar2_atmos_path)


# In[4]:


def write_gar2_atmos(gar2_atmos_path: str, dic_atmos: dict):
    
    tab = open(gar2_atmos_path, 'w')
    
    # Header data: [Fe/H]; number of simulation included; number of mesh point;
    tab.write("{:<6.2f}{:<4d}{:<4d}".format(    dic_atmos['FeH'], dic_atmos['Nsim'], dic_atmos['Nmesh']))
    tab.write("\n")
    
    # logP'
    for ii in range(dic_atmos['Nmesh']): 
        tab.write("{:<20.12e}".format(dic_atmos['logPp'][ii]))
    #end for
    tab.write("\n")
    
    # For each model: logTeff; logg; logP_DIP; logT_DIP; finally an array of logT'
    for mm in range(dic_atmos['Nsim']):
        tab.write(("{:<20.12e}"*4).format(dic_atmos['logTeff'][mm], dic_atmos['logg'][mm],         dic_atmos['logP_dip'][mm], dic_atmos['logT_dip'][mm]))

        for ii in range(dic_atmos['Nmesh']):
            tab.write("{:<20.12e}".format(dic_atmos['logTp'][mm,ii]))
        #end if

        tab.write("\n")
    #end for

    tab.close()
    print('gar2 atmosphere table written in path \n', gar2_atmos_path)
    
    return


# In[ ]:




