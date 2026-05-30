
# coding: utf-8

# In[1]:

#!/usr/bin/env python


# In[2]:

import numpy as np
import xml.etree.cElementTree as ET


# In[4]:

# This function is designed for reading data from the .xml file generated from Plot Digitizer.
def read_xmlplot(xml_path: str):
    
    tree = ET.ElementTree(file=xml_path)
    root = tree.getroot()
    
    mat_data = np.empty([1000,2], dtype=float)
    ii = 0
    # Iterate all elements in the sub-structure of .xml file.
    for subelem in root:
        
        # Read data points with attribute 'dx' and 'dy' from .xml file, 
        # then store data in a matrix
        if (subelem.tag == 'point'):
        
            mat_data[ii,0] = float(subelem.attrib['dx'])
            mat_data[ii,1] = float(subelem.attrib['dy'])
        
            ii = ii + 1
        
    
    mat_data = mat_data[0:ii,:]
    return mat_data


# In[ ]:

#import os
#xml_path = os.getcwd() + '/SN01_fig_7_digi.xml'


# In[ ]:



