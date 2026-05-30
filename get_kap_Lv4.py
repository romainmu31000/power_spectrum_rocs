
# coding: utf-8

# In[1]:

#!/usr/bin/env ipython


# In[2]:

import numpy as np
import CEOStab, get_filename_Lv1, read_dat_Lv3
import os

# In[3]:

# Evaluate the Rosseland mean opacity for one snapshot of a Stagger-grid model.
# Input: 1. name and version of grid.
# 2. dat_file_name: The full path of .dat file.
# 3. reference: opacity scale, '500' or 'Ross'
# 4. compute: if 'alpha' then return the Rosseland mean absorption coefficient;
# if 'kappa' then return the Rosseland mean mass absorption coefficient
# kappa = alpha/density
# 5. noghost = True/False, inlcude ghost layers or not?
# Output: opacity data cube of this snapshot, in simuation unit.
def get_kap(grid_name: str, vmod: str, dat_file_name: str, \
reference: str, compute: str, noghost=True):
    
    # Read density and internal energy per mass data from .dat file
    arr_rho = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod, \
    str_dir=dat_file_name, str_output='density', noghost=noghost)
    arr_e_permass = read_dat_Lv3.read_dat(grid_name=grid_name, vmod=vmod, \
    str_dir=dat_file_name, str_output='internal_energy_per_mass', noghost=noghost)

    # Obtain the path of EOS table.
    eos_path = dat_file_name
    while eos_path[-1]!='/' or eos_path==dat_file_name:
        eos_path=eos_path[:-1]
    eos_path = os.path.join(eos_path,'EOSrhoe.tab')
    # Open the EOS table and read it. Physical quantities in the table are in cgs units.
    eosfile = CEOStab.CEOStab(tabfile=eos_path, read=True)

    # ln_rhokap -- ln(rho*kap_{Ross/500}), where kap is Rosseland mean opacity
    # or opacity at 500nm, depend on 'reference'.
    # Bear in mind that density and internal energy per mass from the simulation
    # do not have cgs unit, so in order to get the correct ln_rhokap
    # (absorption coefficient), we must first convert it to cgs unit.
    # The returned ln(rho*kap_Ross) is also in cgs unit.
    if reference == 'Ross':
        ln_rhokap = eosfile.lookup_eos(np.log(arr_rho * 1.0e-7), \
        np.log(arr_e_permass * 1.0e+12), 1, 0, linear = False)
    elif reference == '500':
        ln_rhokap = eosfile.lookup_eos(np.log(arr_rho * 1.0e-7), \
        np.log(arr_e_permass * 1.0e+12), 5, 0, linear = False)
    else:
        print('''Wrong reference scale! Use either "Ross" for the
        Rosseland opacity, or "500" for the opacity at 500nm.''')
        return

    # Get rho*kap_Ross and convert it back to simulation unit.
    rhokap = np.exp(ln_rhokap) * 1e8

    # Return the Rosseland mean absorption coefficient
    # (or mass absorption coefficient) in simuation unit.
    if compute=='alpha':
        return rhokap
    elif compute=='kappa':
        return np.divide(rhokap, arr_rho)
    else:
        print("""Error: Please set 'compute' as 'alpha' to get absorption coefficient
        or 'kappa' to get Rosseland mean opacity.""")
        return


# In[ ]:
