#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np


# In[2]:


def sigma2fwhm(sigma):
    return sigma * np.sqrt(8 * np.log(2))


# In[3]:


def fwhm2sigma(fwhm):
    return fwhm / np.sqrt(8 * np.log(2))


# In[4]:


# f(x)
# Optional input: truncate -- if the Gaussian kernel is truncated?
# n_sigma -- truncate at n_sigma * sigma, only useful when truncate is True
def smooth_Gaussian(x_vals, f_vals, FWHM: float, truncate=False, n_sigma=2.0):
    
    # Standard deviation of the Gaussian.
    sigma = fwhm2sigma(FWHM)
    
    smoothed_vals = np.zeros(f_vals.shape, dtype=float)
    ii = 0
    for x_position in x_vals:
        if truncate:
            # Mask points within +-2sigma
            mask = np.abs(x_vals - x_position) <= n_sigma*sigma
            # Construct truncated Gaussian kernel
            kernel = np.exp(-(x_vals[mask] - x_position)**2 / (2.0*sigma**2))
            kernel = kernel / kernel.sum()
            smoothed_vals[ii] = np.sum(f_vals[mask] * kernel)
        else:
            kernel = np.exp(-(x_vals - x_position)**2 / (2 * sigma**2))
            kernel = kernel / sum(kernel)
            smoothed_vals[ii] = sum(f_vals * kernel)
        #end if
        
        ii = ii + 1
        
    return smoothed_vals


# In[ ]:





# In[8]:


'''
# Make numpy print 4 significant digits for prettiness
np.set_printoptions(precision=4, suppress=True)
np.random.seed(5) # To get predictable random numbers

n_points = 40
x_vals = np.arange(n_points)
y_vals = np.random.normal(size=n_points)
smooth_Gaussian(x_vals=x_vals, f_vals=y_vals, FWHM=4)
'''


# In[ ]:




