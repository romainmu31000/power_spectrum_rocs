#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import matplotlib.pyplot as plt


# In[2]:


# Returns indexes used to cut the mean 3D model.
# Input: 1. sad -- array contains super-adiabatic temperature gradient
# 2. ym -- geometric depth
# 3. Ptot -- total pressure
# 4. ind_deep -- index specifying the start of the deep part of the simulation
def get_cut_index(sad, ym, Ptot, ind_deep=-60, plot=False):
    
    # 1. Super-adiabatic gradient, approaching to 0 as we move deeper in the 
    # convection zone. Therefore it is an indicator of bottom boundary effect. 
    # We determine the "physical part" of the model from this criteria by finding 
    # the minimum grad_T - grad_ad near the bottom of simulation box.
    ind_min_sad = np.argwhere(sad==np.min(sad[ind_deep:-2]))
    ind_min_sad = int(ind_min_sad)
    print('Index near the bottom boundary where the super-adiabatic \n' +     'temperature gradient is minimum:', ind_min_sad)
    
    if plot:
        plt.plot(ym[ind_deep:], sad[ind_deep:], 'm^')
        plt.plot(ym[ind_min_sad], sad[ind_min_sad], 'ko', label='Matching point')
        plt.xlabel('Geometric depth  [Mm]', color='black')
        plt.ylabel(r'$\nabla_T - \nabla_{\rm ad}$', color='black')
        plt.legend()
        #plt.savefig('fig_mp_superad_' + grid_name + '.pdf', \
        #format='pdf', bbox_inches='tight')
        plt.show()
        plt.close()
    #end if
        
    #if (len(ind_min_sad)==1):
    #    ind_min_sad = int(ind_min_sad)
    #    print('''Index near the bottom boundary where the super-adiabatic 
    #    temperature gradient is minimum:''', ind_min_sad)
    #else:
    #    print('Error: two identical mininum (nabla_T - nabla_ad) values.')
    #end if

    # 2. Total pressure increment.
    # Add one artificial point at the beginning of the array so that the shape
    # of diff_Ptot is the same as the pressure array.
    diff_Ptot = np.diff(Ptot, prepend=Ptot[0]+0.01)
    # According to the equation of hydrostatic, total pressure should increase 
    # when moving to the stellar interior. Inversion in total pressure is unphysical, 
    # and all parts above the pressure inversion point should be discarded.
    ind_P_inv = np.argwhere(diff_Ptot[:ind_min_sad]<0.0).max()
    
    return ind_P_inv, ind_min_sad


# In[ ]:




