
# coding: utf-8

# In[1]:

#!/usr/bin/env ipython


# In[2]:

import numpy as np
import get_filename_Lv1


# In[3]:

# Input: 1. name and version of model.
# 2. Initial and final snapshot label.
# 3. Time interval.
# 4. Time difference between two consecutive snapshots.
# (Both 3 and 4 are in simulation unit, and 3 must be integral multiples of 4.)
# Output: matrix that contains snapshot index and the corresponding time 
# (in simulation unit).
def read_timefile(grid_name: str, vmod: str, num_ini_snap: int, num_fin_snap: int, dt: float, dt_simu: float):
    
    # First check.
    if (dt%dt_simu != 0):
        print("Error: Sampling interval must be integral multiples of " +         str(dt_simu) + "times 100 second!")
        return
    
    # .tim file contains the time (in unit of 100s) for each snapshot.
    tim_path = get_filename_Lv1.get_filename(    grid_name=grid_name, vmod=vmod, choice='.tim')[0]
    
    # Open the binary .tim file
    tim_file = open(tim_path, mode='rb')

    # The number of snapshot to read is determined by the user.
    t_snap = np.empty(num_fin_snap+1, dtype=float)
    dt_snap = np.empty(num_fin_snap+1, dtype=float)
    num_snap = np.empty(num_fin_snap+1, dtype=int)
    for ii in range(num_fin_snap+1):
        # t_snap is the corresponding time (in unit of 100s) for each snapshot.
        arr_time_wrong = np.fromfile(tim_file, dtype='f4', count=2)
        t_snap[ii], dt_snap[ii] = arr_time_wrong.newbyteorder()
        # num_snap marks the sequence of snapshots.
        arr_num_wrong = np.fromfile(tim_file, dtype='i4', count=2)
        dummy, num_snap[ii] = arr_num_wrong.newbyteorder()
    
    # Close the file
    tim_file.close()

    # Repair the very first entry of the .tim file. 
    # Timestep is 0.3*100s in the current solar simulation.
    t_snap[0] = dt_simu
    num_snap[0] = 0
    
    # Select the time record based on the sampling interval 
    # and initial (final) snapshot label.
    num_multip = int(dt / dt_simu)
    t_snap = t_snap[num_ini_snap::num_multip]
    num_snap = num_snap[num_ini_snap::num_multip]
    
    # Return a matrix with label of snapshots and its corresponding time.
    return np.column_stack((num_snap, t_snap))


# In[ ]:



