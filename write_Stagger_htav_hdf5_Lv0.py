#!/usr/bin/env python
# coding: utf-8

# In[1]:


import h5py
import numpy as np


# In[2]:


# Get necessary information for writing HDF5 file
def get_info():
    
    #=============Dictionary contains all possible output quantities with=============#
    #=====their name, unit and conversion factor from simulation unit to cgs unit=====#
    #=============================Global variables first=============================#
    dic_info = dict({    'Teff': dict({'name': 'time-averaged mean effective temperature',     'unit': 'K', 'convert_from_simu_to_cgs': 1.0}),     'logg': dict({'name': 'log10 surface gravitational acceleration',     'unit': 'log[cm/s^2]', 'convert_from_simu_to_cgs': 1.0}),     'FeH': dict({'name': 'metallicity (iron-hydrogen ratio with respect to the Sun)',     'unit': 'none', 'convert_from_simu_to_cgs': 1.0}),     'alphaFe': dict({'name': 'alpha-enhancement ' +     '(the ratio of alpha elements and iron with respect to the Sun)',     'unit': 'none', 'convert_from_simu_to_cgs': 1.0}),     'Nsnap': dict({'name': 'number of simulation snapshot used in averaging',     'unit': 'none', 'convert_from_simu_to_cgs': 1}),     'sbot': dict({'name': 'specific entropy of the incoming flow, ' +     'also called bottom entropy',     'unit': 'erg/g/K', 'convert_from_simu_to_cgs': 1e12}),     })
    #------------------------------Basic quantities------------------------------#
    dic_info.update({    'T':   dict({'name': 'temperature', 'unit': 'K', 'convert_from_simu_to_cgs': 1.0}),     'rho': dict({'name': 'density', 'unit': 'g/cm^3', 'convert_from_simu_to_cgs': 1e-7}),     'em':  dict({'name': 'internal energy per mass', 'unit': 'erg/g',     'convert_from_simu_to_cgs': 1e12}),     'ym':  dict({'name': 'vertical mesh', 'unit': 'cm', 'convert_from_simu_to_cgs': 1e8}),     'tauRoss':dict({'name': 'Rosseland optical depth', 'unit': 'none',     'convert_from_simu_to_cgs': 1.0}),     'tau500': dict({'name': 'monochromatic optical depth at 500nm wavelength, ' +     'computed from continuum opacity', 'unit': 'none',     'convert_from_simu_to_cgs': 1.0}),     'kapRoss':dict({'name': 'Rosseland mean opacity (per unit mass)', 'unit': 'cm^2/g',     'convert_from_simu_to_cgs': 0.1}),     'cmd': dict({'name': 'column mass density, computed via int rho(x,y,z) dy, ' +     'where y is the vertical coordinate', 'unit': 'g/cm^2',     'convert_from_simu_to_cgs': 10.0}),     })
    #-----------------------Quantities derived from EOS-----------------------#
    dic_info.update({    'h': dict({'name': 'enthalpy per mass', 'unit': 'erg/g',     'convert_from_simu_to_cgs': 1e12}),     's': dict({'name': 'entropy per mass (specific entropy); ' +     'note that the zero point of entropy is defined arbitrarily, ' +     'therefore the absolute entropy value has no physical meaning, ' +     'only relative value matters', 'unit': 'erg/g/K', 'convert_from_simu_to_cgs': 1e12}),     'Gamma_ad': dict({'name': 'first adiabatic exponent', 'unit': 'none',     'convert_from_simu_to_cgs': 1.0}),     'grad_ad':  dict({'name': 'adiabatic temperature gradient; ' +     'nabla_ad = (partial lnT / partial lnP)_ad, ' +     'where the subscript ad stands for constant entropy', 'unit': 'none',     'convert_from_simu_to_cgs': 1.0}),     'cs': dict({'name': 'adiabatic sound speed', 'unit': 'cm/s',     'convert_from_simu_to_cgs': 1e6}),     'cP': dict({'name': 'specific heat capacity at constant pressure; ' +     'cP = (partial h / partial T)_P', 'unit': 'erg/g/K',     'convert_from_simu_to_cgs': 1e12}),     'cV': dict({'name': 'specific heat capacity at constant volume; ' +     'computed via cV = (partial em / partial T)_rho', 'unit': 'erg/g/K',     'convert_from_simu_to_cgs': 1e12}),     'demdrho_T': dict({'name': '(partial em / partial rho)_T', 'unit': 'erg*cm^3/g^2',     'convert_from_simu_to_cgs': 1e19}),     'dPdrho_T':  dict({'name': '(partial P / partial rho)_T', 'unit': 'erg/g',     'convert_from_simu_to_cgs': 1e12}),     'dPdT_rho':  dict({'name': '(partial P / partial T)_rho', 'unit': 'erg/cm^3/K',     'convert_from_simu_to_cgs': 1e5}),     })
    #---------------------------Pressures---------------------------#
    dic_info.update({    'Pther': dict({'name': 'thermal (gas plus radiation) pressure', 'unit': 'g/cm/s^2',     'convert_from_simu_to_cgs': 1e5}),     'Pturb': dict({'name': 'turbulent pressure, computed via: ' +     '<Pturb>_h = <rho*v_vert^2>_h - [<rho*v_vert>_h^2 / <rho>_h]), ' +     'where <...>_h represents horizontal average', 'unit': 'g/cm/s^2',     'convert_from_simu_to_cgs': 1e5}),     'Ptot':  dict({'name': 'total (thermal plus turbulent) pressure', 'unit': 'g/cm/s^2',     'convert_from_simu_to_cgs': 1e5}),     })
    #---------------------------dynamical variables---------------------------#
    dic_info.update({    'px': dict({'name': 'momentum density, x (horizontal) component',     'unit': 'g/cm^2/s', 'convert_from_simu_to_cgs': 0.1}),     'py': dict({'name': 'momentum density, vertical component',     'unit': 'g/cm^2/s', 'convert_from_simu_to_cgs': 0.1}),     'pz': dict({'name': 'momentum density, z (horizontal) component',     'unit': 'g/cm^2/s', 'convert_from_simu_to_cgs': 0.1}),     'vx_rho_weight': dict({'name': 'density weighted horizontal average of velocity, ' +     'x component, computed via <rho*vx>_h/<rho>_h', 'unit': 'cm/s',     'convert_from_simu_to_cgs': 1e6}),     'vy_rho_weight': dict({'name': 'density weighted horizontal average of velocity, ' +     'y (vertical) component, computed via <rho*vy>_h/<rho>_h', 'unit': 'cm/s',     'convert_from_simu_to_cgs': 1e6}),     'vz_rho_weight': dict({'name': 'density weighted horizontal average of velocity, ' +     'z component, computed via <rho*vz>_h/<rho>_h', 'unit': 'cm/s',     'convert_from_simu_to_cgs': 1e6}),     'vx': dict({'name': 'simple horizontal average of velocity in x direction, <vx>',     'unit': 'cm/s', 'convert_from_simu_to_cgs': 1e6}),     'vy': dict({'name': 'simple horizontal average of vertical velocity, <vy>',     'unit': 'cm/s', 'convert_from_simu_to_cgs': 1e6}),     'vz': dict({'name': 'simple horizontal average of velocity in z direction, <vz>',     'unit': 'cm/s', 'convert_from_simu_to_cgs': 1e6}),     'vxrms': dict({'name': 'standard deviation of horizontal velocity in x direction, ' +     'also called the root-mean-square of velocity fluctuation',     'unit': 'cm/s', 'convert_from_simu_to_cgs': 1e6}),     'vyrms': dict({'name': 'standard deviation of vertical velocity, ' +     'also called the root-mean-square of velocity fluctuation',     'unit': 'cm/s', 'convert_from_simu_to_cgs': 1e6}),     'vzrms': dict({'name': 'standard deviation of horizontal velocity in z direction, ' +     'also called the root-mean-square of velocity fluctuation',     'unit': 'cm/s', 'convert_from_simu_to_cgs': 1e6}),     'pvx': dict({'name': 'momentum flux, x (horizontal) component',     'unit': 'g/cm/s^2', 'convert_from_simu_to_cgs': 1e5}),     'pvy': dict({'name': 'momentum flux, vertical component',     'unit': 'g/cm/s^2', 'convert_from_simu_to_cgs': 1e5}),     'pvz': dict({'name': 'momentum flux, z (horizontal) component',     'unit': 'g/cm/s^2', 'convert_from_simu_to_cgs': 1e5}),     })
    #-------------------------Others-------------------------#
    dic_info.update({    'ne': dict({'name': 'electron number density', 'unit': 'cm^-3',     'convert_from_simu_to_cgs': 1.0}),     'grad_T': dict({'name': 'mean temperature gradient, computed via dln<T>/dln<P> ' +     'along the vertical direction, where <...> stands for horizontal averaging',     'unit': 'none', 'convert_from_simu_to_cgs': 1.0}),     'N2_div_g': dict({'name': 'the square of buoyancy frequency ' +     '(also called Brunt-Vaisala frequency) divided by surface gravity, N^2/g; ' +     'computed based on Eq.5.35 of the Stellar interior book (Hansen et al.)',     'unit': 'cm', 'convert_from_simu_to_cgs': 1e8}),     'dlnPdy': dict({'name': 'thermal pressure gradient along the vertical direction, ' +     'dlnP/dy', 'unit': '1/cm', 'convert_from_simu_to_cgs': 1e-8}),     'dlnTdy': dict({'name': 'temperature gradient along the vertical direction, ' +     'dlnT/dy', 'unit': '1/cm', 'convert_from_simu_to_cgs': 1e-8}),     'Fenty': dict({'name': 'enthalpy flux in vertical direction, rho*h*vy',     'unit': 'erg/cm^2/s', 'convert_from_simu_to_cgs': 1e11}),     'Fkiny': dict({'name': 'kinetic energy flux in vertical direction, ' +     '0.5*rho*vy*v^2, where v is the total velocity',     'unit': 'erg/cm^2/s', 'convert_from_simu_to_cgs': 1e11}),     })
    
    return dic_info


# In[3]:


# Input: 1. h5f_path -- full path of output HDF5 file
# 2. average_type -- type of averaging, e.g. 'hav', 'pLav', 'tauRav'
# 3. lst_quan -- list of output quantities
# 4. dic_data -- dictionary that stores horizontal- and time-averaged simulation data
# Optional input: 5. write_DIP -- write the value of quantities at the density
# inflection point? If True, save the value as an attribute. This is only useful
# for the interpolation of mean 3D models.
def write_Stagger_htav_hdf5(h5f_path: str, average_type: str, lst_quan: list, dic_data: dict, dic_glo=None, write_DIP=False, dic_DIP=dict()):
     
    # Necessary information for writing the HDF5 file
    dic_info = get_info()
    
    # Write HDF5 file
    hf = h5py.File(h5f_path, 'w')
    
    # Global information (header)
    if not (dic_glo is None):
        grp_glo = hf.create_group('header')
        grp_glo.attrs['description'] = 'global information of the model, including, ' +         'for example, model mean Teff and logg'
        
        for quan in dic_glo.keys():
            dset_glo = grp_glo.create_dataset(quan,             data=dic_glo[quan] * dic_info[quan]['convert_from_simu_to_cgs'])
        
            dset_glo.attrs['name'] = dic_info[quan]['name']
            dset_glo.attrs['unit'] = dic_info[quan]['unit']
        #end for
    #end if

    #------------------------------Mean stratification------------------------------#
    if (average_type=='hav'):
        grp_hav = hf.create_group('hav')
        grp_hav.attrs['description'] = 'horizontal- and time-averaged quantities, ' +         'averaged over constant geometric depth'
        
    elif (average_type=='pLav'):
        grp_hav = hf.create_group('pLav')
        grp_hav.attrs['description'] = 'horizontal- and time-averaged quantities, ' +         'averaged over the reference column mass density, which is ' +         'the horizontal- and time-averaged int rho(x,y,z,t) dy ' +         '(rho is density, y is depth, t is time). The horizontal- and time-averaged ' +         'column mass density frame is also called the pseudo-Lagrangian frame.'
        
    elif (average_type=='tauRav'):
        grp_hav = hf.create_group('tauRav')
        grp_hav.attrs['description'] = 'spatial- and time-averaged quantities, ' +         'the spatial average is done on surfaces with constant Rosseland optical depth ' +         '(the so-called isotau surface).'
        
    elif (average_type=='tau5av'):
        grp_hav = hf.create_group('tau5av')
        grp_hav.attrs['description'] = 'spatial- and time-averaged quantities, ' +         'the spatial average is done on surfaces with constant monochromatic ' +         'optical depth at 500nm (tau500), which is computed from the ' +         'continuum extinction coefficient at 500nm.'
        
    else:
        print('Warning: average_type not provided or not supported, stop here.')
        print('HDF5 file written in path \n', h5f_path)
        hf.close()
        return
    #end if

    # Loop over all output quantities.
    for quan in lst_quan:
        if write_DIP:
            # Don't convert to cgs unit if write_DIP=True. 
            dset = grp_hav.create_dataset(quan, data=dic_data[quan])
            dset.attrs['value_at_density_inflection'] = dic_DIP[quan]
        else:
            dset = grp_hav.create_dataset(quan,             data=dic_data[quan] * dic_info[quan]['convert_from_simu_to_cgs'])
        #end if
        dset.attrs['name'] = dic_info[quan]['name']
        dset.attrs['unit'] = dic_info[quan]['unit']
    #end for

    hf.close()
    
    print(average_type + ' HDF5 file written in path \n', h5f_path)
    return


# In[4]:


#import os
#import load_av_data_Lv0, glo_para_Lv0


# In[5]:


'''
glo_para_Lv0.glo_para()

grid_name = 'sun'
data_dir = os.path.join(glo_para_Lv0.STAG_DIR, grid_name, 'postp')
num_ss = 3000
lst_3D_quan = list(['tauRoss', 'T', 'rho', 'Pther', 'Pturb'])
#'vy', 'vymean', 'vyrms'])
average_type = 'hav' #'pLav'

write_DIP = True
dic_DIP = dict()
ii = 0
for quan in lst_3D_quan:
    ii = ii + 1
    dic_DIP.update({quan: ii})

dic_hav = load_av_data_Lv0.load_av_data(grid_name=grid_name, \
data_dir=data_dir, num_ss=num_ss, lst_quan=lst_3D_quan, choice='hav', tav=True)

h5_name = 'test_av.hdf5'
'''


# In[6]:


#write_Stagger_htav_hdf5(h5f_path=h5_name, average_type=average_type, \
#lst_quan=lst_3D_quan, dic_data=dic_hav, write_DIP=write_DIP, dic_DIP=dic_DIP)


# In[7]:


#h5f = h5py.File(h5_name, 'r')


# In[8]:


#h5f['hav/Pther'].attrs['value_at_density_inflection']


# In[ ]:




