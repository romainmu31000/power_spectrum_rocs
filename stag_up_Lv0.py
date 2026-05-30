
# coding: utf-8

# In[1]:

#!/usr/bin/env ipython


# In[2]:

import numpy as np


# In[3]:

# Physical quantity f is centered on (i-0.5,j,k) or (i,j-0.5,k) or (i,j,k-0.5),
# fifth order stagger.
def stag_up(f, component):
    
    c = 3.0/256.0
    b = -25.0/256.0
    a = 75.0/128.0
    
    # Note: x-axis is the third axis (axis=2) rather than the first axis,
    # and z-axis is the first axis (axis=0)
    if component=='x':
        axis_ind = 2
    elif component=='y':
        axis_ind = 1
    elif component=='z':
        axis_ind = 0
    else:
        print("Error: Please specify which component ('x', 'y' or 'z') you want to stagger.")
        return
    
    # The returned f is centered on (i,j,k).
    return c*(np.roll(f, 2, axis=axis_ind) + np.roll(f, -3 ,axis=axis_ind))          + b*(np.roll(f, 1, axis=axis_ind) + np.roll(f, -2, axis=axis_ind))          + a*(f + np.roll(f, -1, axis=axis_ind))


# In[ ]:



