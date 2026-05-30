
# coding: utf-8

# In[1]:

#!/usr/bin/env ipython


# In[2]:

import numpy as np
from scipy import interpolate


# In[3]:

# Find the location in 1D model where 1D and <3D> pressure is the same,
# give also the corrected matching point in 3D coordinate.
# Input: 1. mean 3D pressure.
# 2. geometric depth in 3D simulation.
# 3. 1D pressure
# 4. 1D radius.
# 5. Selected matching point in 3D coordinate (in simulation unit).
# Output: 1. Corrected location of 3D matching point.
# 2. Location of matching point in 1D model (same unit as 1D radius).
def get_1D_match_point(pressure_3D, ym, pressure_1D, radius_1D, mpoint_depth_in_3D: float):
    
    # Check 1D and <3D> pressure and radius profile first.
    if (pressure_1D.shape!=radius_1D.shape) or (pressure_3D.shape!=ym.shape):
        print('''Error: Pressure and radius array don't have same size!''')
        return
    
    # Determine the matching point in 3D model.
    mpoint_ind = np.argmin(np.abs(ym - mpoint_depth_in_3D))
    mpoint_loc = ym[mpoint_ind]
    # Convert pressure at 3D matching point from simulation to cgs unit.
    mpoint_pres = pressure_3D[mpoint_ind] * 1e+05
    
    # Evaluate the radius in 1D model at which the pressure is the same.
    if radius_1D[1] > radius_1D[0]:
        func_x_P = interpolate.splrep(radius_1D, pressure_1D - mpoint_pres, s=0)
    elif radius_1D[1] < radius_1D[0]:
        func_x_P = interpolate.splrep(radius_1D[::-1], pressure_1D[::-1] - mpoint_pres, s=0)
    # The location of matching point in 1D model (same unit as 1D radius).
    x_mpoint_1D = interpolate.sproot(func_x_P, mest=1)
    
    return mpoint_loc, x_mpoint_1D


# In[ ]:



