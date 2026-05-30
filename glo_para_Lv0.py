#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os
import platform

# In[2]:


# Global parameters, depend on machines.
import os
import platform

def glo_para(DIR_PATH='', STAGDIR='',SAVEDIR=''):
    global STAG_DIR, AMDE_DIR, AMDL_DIR, ATMO_WORK, SYSTEM, DIRPATH, SAVE_DIR
    
    # Check OS 
    exploitation_sys = platform.system()
    if exploitation_sys == 'Windows': 
        HOME = 'USERPROFILE'
    else: 
        HOME = 'HOME'

    if 'STAG_DIR' not in globals() or not STAG_DIR:
        SYSTEM = os.name
        SAVE_DIR = SAVEDIR
        DIRPATH = DIR_PATH
        STAG_DIR = STAGDIR 
        AMDL_DIR = os.path.join(os.environ[HOME], 'Desktop', 'adiplspkg', 'models')
        AMDE_DIR = os.path.join(os.environ[HOME], 'Desktop', 'adiplspkg', 'models')
        ATMO_WORK = os.path.join(os.environ[HOME], 'Desktop', 'atmo_work')
        
    return

# In[ ]:




