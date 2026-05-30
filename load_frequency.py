#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np


# In[2]:


def load_measured_freq(grid_name: str, reference: str):
    
    print('Measured l=0 p-mode cyclic frequencies, all in 10^-6 Hz.')
    print('Reference format: SurnameYear')
    dic_obs = dict()

    # Chaplin 1998 table 1.
    dic_obs.update( {'sun': dict( {'Chaplin1998': np.array([    1686.6, 1822.2, 1957.4, 2093.5, 2228.6, 2362.8, 2496.1, 2629.6,     2764.1, 2898.9, 3033.7, 3168.5, 3303.4, 3438.9, 3574.8, 3710.4,     3847.1, 3983.0, 4116.1, 4254.0, 4391.8, 4527.8, 4667.4]) } ) } )

    # Broomhall 2009 table 1, but n=7 l=0 mode comes from Davies 2014 table 1.
    # Both paper use BiSON data.
    dic_obs['sun'].update( {'Broomhall': np.array([    972.613, 1117.993, 1263.162, 1407.481, 1548.336, 1686.601,     1822.203, 1957.431, 2093.535, 2228.774, 2362.823, 2496.226,     2629.724, 2764.211, 2899.101, 3033.845, 3168.726, 3303.652,     3439.152, 3575.083, 3710.938, 3847.250, 3984.507]) } )
    
    # Bedding 2010 table 4. Note this frequency set corresponds to 
    # scenatio A in their paper.
    dic_obs.update( {'t65g40m00': dict( {'Bedding2010': np.array([    498.7, 552.2, 607.8, 661.3, 716.8, 769.9, 822.7, 874.5, 928.8, 985.1,     1043.4, 1097.6, 1153.7, 1209.1, 1269.2]) } ) } )
    # Scenario B
    #np.array([415.5, 466.5, 576.0, 630.7, 685.6, 739.2, 793.7, 849.1, \
    #901.9, 957.8, 1015.8, 1073.9, 1126.7, 1182.0, 1238.3, 1295.2, 1352.6])
    dic_obs.update( {'t66g40m00': dict( {'Bedding2010': np.array([    498.7, 552.2, 607.8, 661.3, 716.8, 769.9, 822.7, 874.5, 928.8, 985.1,     1043.4, 1097.6, 1153.7, 1209.1, 1269.2]) } ) } )

    # Bedding 2007 table 1.
    dic_obs.update( {'t59g40m00': dict( {'Bedding2007': np.array([    833.72, 889.87, 945.64, 1004.21, 1062.06, 1118.93, 1176.48]) } ) } )

    # Brandao 2011 table 2.
    dic_obs['t59g40m00'].update( {'Brandao2011': np.array([    660.74, 716.68, 774.79, 831.86, 889.15, 946.11, 1004.32, 1061.66,     1118.67, 1177.76, 1235.31]) } )
    
    # Data from Earl Bellinger, radial mode frequencies 
    # extracted from the TESS lightcurve.
    dic_obs.update( {'t50g38m00': dict( {'Bellinger2019': np.array([    545.83, 666.438, 706.68, 747.37, 829.47, 871.64]) } ) } )
    
    # Epsilon Tau, radial mode frequencies from Arentoft 2019 table 3.
    dic_obs.update( {'t50g27m00': dict({'Arentoft2019': np.array([    35.93, 45.90, 50.90, 55.90, 60.97, 65.81, 70.85, 75.87, 80.90])}) } )
    
    # Epsilon Indi, radial mode frequencies from Campante 2024 table 1.
    dic_obs.update( {'t45g46m00': dict({'Campante2024': np.array([    4518.59, 4720.55, 4919.93, 5121.61, 5322.46, 5525.24, 5726.30])}) } )
    
    return dic_obs[grid_name][reference]


# In[ ]:




