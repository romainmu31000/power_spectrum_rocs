#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import read_meshfile_Lv2, read_hav_Lv0, read_dat_Lv3, get_kap_Lv4, get_EOS_quan_Lv4
import os

# In[2]:


# Calculate optical depth for one snapshot.
# reference = '500' -- optical depth at 500nm;
# reference = 'Ross' -- Rosseland optical depth.
# g_surf: surface gravity in simulation unit.
# The calculation is done is 3D, and one have the option to provide a 2D array
# specifying the optical depth at top of the simulation box.
def get_tau(grid_name: str, vmod: str, dat_path: str, reference: str, arr_taumin=None, g_surf=None, noghost=True, output_taumin=False, hav_path=''):
    
    # Check input.
    if ((arr_taumin is None) and (g_surf is None) and (hav_path=='')):
        print('Error: must provide one of arr_taumin, g_surf, hav_path.')
        return
        
    
    # Give warning if noghost=False.
    if not noghost: print('Warning: computing tau with ghost layers!')

    # Read the .msh file to obtain grid points number
    # and coordinates in vertical direction.
    mesh_path = dat_path
    while mesh_path[-1]!='/' or mesh_path==dat_path:
        mesh_path=mesh_path[:-1]
    mesh_path = os.path.join(mesh_path,grid_name + vmod + '.msh')
    dic_coord = read_meshfile_Lv2.read_meshfile(    grid_name=grid_name, vmod=vmod, noghost=noghost,msh_path=mesh_path)
    num_nx = dic_coord['nx']
    num_ny = dic_coord['ny']
    num_nz = dic_coord['nz']
    arr_ym = dic_coord['y']

    # Compute absorption coefficients (in simulation unit) for one snapshot,
    # alpha = rho * kap_{Ross/500}.
    arr_alpha = get_kap_Lv4.get_kap(grid_name=grid_name, vmod=vmod,     dat_file_name=dat_path, reference=reference, compute='alpha',     noghost=noghost)

    #-----Compute tau_min from Regner's suggestion if it is not set------#
    if arr_taumin is None:
        # Density and thermal pressure at the top layer of simulation box.
        arr_rho_top = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod,         str_dir=dat_path, str_output='density', noghost=noghost)[:,0,:]
        arr_Pther_top = get_EOS_quan_Lv4.get_EOS_quan(grid_name=grid_name, vmod=vmod,         dat_path=dat_path, noghost=noghost)['Pther'][:,0,:]

        # If surface gravity is not provided, read .hav file to get it.
        if g_surf is None:
            dic_header = read_hav_Lv0.read_hav(hav_path=hav_path, header_only=True)
            # In simulation unit.
            g_surf = dic_header['gy']

        # Estimate the initial tau_Ross value from Regner's comment,
        # tau(x,ytop,z) = alpha(x,ytop,z) * [<P>/(2g<rho>) / mu],
        # where mu = 1 in vertical case.
        arr_taumin = arr_alpha[:,0,:] *         ( np.mean(arr_Pther_top) / (2.0*g_surf*np.mean(arr_rho_top)) )

    #------------------------------------------------------------------#

    # Check the shape of tau_min.
    if (arr_taumin.shape[0] != num_nx) or (arr_taumin.shape[1] != num_nz):
        print("Error: array 'arr_taumin' doesn't have the right shape!")
        return

    arr_tau = np.empty([num_nx, num_ny, num_nz], dtype=float)
    arr_dtau = np.empty([num_nx, num_ny, num_nz], dtype=float)
    # Set initial condition: dtau_0 = 0.5 * (0+alpha(y_0)) * (y_1 - y_0)
    # and arr_taumin are the initial values of tau.
    arr_dtau[:,0,:] = 0.5 * arr_alpha[:,0,:] * (arr_ym[1] - arr_ym[0])
    arr_tau[:,0,:]  = arr_taumin + arr_dtau[:,0,:]

    for jj in range(1,num_ny):
        # Integrate along vertical direction using the trapezoid rule.
        # dtau_i = (1/2) * (alpha(y_i-1) + alpha(y_i)) * (y_i - y_i-1)
        dy = arr_ym[jj] - arr_ym[jj-1]
        arr_dtau[:,jj,:] = 0.5 * (arr_alpha[:,jj-1,:] + arr_alpha[:,jj,:]) * dy
        arr_tau[:,jj,:] = arr_tau[:,jj-1,:] + arr_dtau[:,jj,:]

    # Initial tau_Ross value can be returned if required.
    if output_taumin:
        return arr_tau, arr_taumin
    else:
        return arr_tau


# In[ ]:




