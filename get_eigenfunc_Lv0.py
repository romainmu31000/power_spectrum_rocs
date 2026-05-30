#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np


# In[2]:


# Calculate the eigenfunction in frequency domain from the vertical velocity.
# Attention: this routine is only meaningful at frequencies where there are 
# oscillation modes. Therefore, a large part of the output F_xi array does not 
# have any physical meaning.
# Input: 1. mat_ss_vy -- horizontal averaged vertical velocity.
# 2. dt -- simulation time interval, in simulation unit.
def get_eigenfunc(mat_ss_vy, dt: float):
    
    num_ss = np.shape(mat_ss_vy)[0]
    num_ny = np.shape(mat_ss_vy)[1]
    
    # Horizontal-averaged vertical velocity in frequency domain.
    F_vy = np.empty(mat_ss_vy.shape, dtype=complex)
    Re_vy = np.empty(mat_ss_vy.shape, dtype=float)
    Im_vy = np.empty(mat_ss_vy.shape, dtype=float)
    PS_vy = np.empty(mat_ss_vy.shape, dtype=float)
    for jj in range(num_ny):
        # See get_damping_Lv3 for the constant when doing Fourier transform.
        F_vy[:,jj] = (np.sqrt(2.0) / num_ss) * np.fft.fft(mat_ss_vy[:,jj], norm=None)
        Re_vy[:,jj] = np.real(F_vy[:,jj])
        Im_vy[:,jj] = np.imag(F_vy[:,jj]) 
        PS_vy[:,jj] = np.absolute(F_vy[:,jj])**2
    #end for
    
    # Axis of cyclic frequency.
    nu_coord = np.arange(0.0,num_ss) / (num_ss*dt)
    
    # Eigenfunction in frequency domain can be obtained from F_vy.
    F_xi = np.empty(mat_ss_vy.shape, dtype=complex)
    for jj in range(num_ny): F_xi[:,jj] = F_vy[:,jj] / (1j * (2.0*np.pi * nu_coord))
        
    
    return dict({'nu': nu_coord, 'F_xi': F_xi,      'F_vy': F_vy, 'Im_vy': Im_vy, 'Re_vy': Re_vy, 'PS_vy': PS_vy})


# \begin{equation}
# \mathcal{F}[\xi] = \frac{1}{i\omega}\mathcal{F}[v_y]
# \end{equation}

# In[3]:


'''
import os
import glo_para_Lv0, load_av_data_Lv0
glo_para_Lv0.glo_para()

grid_name = 'sun'
num_ss = 3000
dt = 30.0
av_dir = os.path.join(glo_para_Lv0.STAG_DIR, grid_name, 'postp')

dic_hav = load_av_data_Lv0.load_av_data(grid_name=grid_name, data_dir=av_dir, 
num_ss=num_ss, lst_quan=list(['vy']), tav=False, choice='hav')
'''


# In[4]:


#dic_Fxi = get_eigenfunc(mat_ss_vy=dic_hav['vy'], dt=dt)


# In[ ]:




