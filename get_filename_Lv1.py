#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os
import glo_para_Lv0


# In[2]:


# 'vmod' is the version of the Stagger-grid. E.g., 05 for the fifth version.
# 'choice' can be '.dat', '.scr', '.dmp' (currently only the flux dump file), 
# '.hav', '.msh', '.tim', 'EOS' or 'kaprhoT'.
def get_filename(grid_name: str, vmod: str ,choice: str):
    
    # Get global parameters.
    glo_para_Lv0.glo_para()
    
    # The path that contains all data of this grid.
    # See if the path is already given at glo_para_Lv0.DIRPATH.
    try:
        str_dirpath = os.path.join(glo_para_Lv0.DIRPATH,grid_name+vmod)
        
    except AttributeError:
        # If not, construct the path from global parameter EXP for specific project.
        try: 
            if glo_para_Lv0.EXP=='pdrive':
                # If EXP is pdrive then must also give DRIVE and POMEGA.
                str_dirpath = os.path.join(glo_para_Lv0.STAG_DIR, glo_para_Lv0.EXP,                 grid_name, glo_para_Lv0.DRIVE, glo_para_Lv0.POMEGA)
            elif glo_para_Lv0.EXP in list(['newgrid', 'shallow', 'deep']):
                str_dirpath = os.path.join(glo_para_Lv0.STAG_DIR, glo_para_Lv0.EXP,                 grid_name, vmod)
            else:
                # In other cases, the path will be 'STAG_DIR/EXP/grid_name'
                str_dirpath = os.path.join(glo_para_Lv0.STAG_DIR, glo_para_Lv0.EXP,                 grid_name)
            #end if

        except AttributeError:
            # The default path if neither DIRPATH nor EXP was set.
            str_dirpath = os.path.join(glo_para_Lv0.STAG_DIR, grid_name)
        #end try
    #end try

    one_entry_start = list(['EOS', 'kaprhoT'])
    one_entry_end = list(['.msh', '.mshtxt', '.tim', '.scr'])
    multi_entry_end = list(['.dat', '.dmp', '.hav'])
        
    # Create a list to store the path of data files.
    list_file_path = list()
    for str_filename in os.listdir(str_dirpath):
        # Collect the path for .dat, .dmp or .hav files.
        if choice in multi_entry_end:
            if str_filename.endswith(choice) and str_filename.startswith(grid_name + vmod):
                list_file_path.append( os.path.join(str_dirpath, str_filename) )
            
        # Obtain the path of .msh or .tim file, only the FIRST .msh/.tim is read.
        elif choice in one_entry_end:
            if str_filename.endswith(choice) and str_filename.startswith(grid_name + vmod):
                list_file_path.append( os.path.join(str_dirpath, str_filename) )
                break
                    
        # Obtain the path of EOS table, only one table is read.
        elif choice in one_entry_start:
            if str_filename.startswith(choice):
                list_file_path.append( os.path.join(str_dirpath, str_filename) )
                break
            
        else:
            print('''Error, please specify the suffix 
            -- .dat, .dmp, .hav, .msh, .mshtxt, .tim, EOS or kaprhoT?''')
            break
    
    # Sort the list before outputing
    list_file_path.sort()    
    return list_file_path


# In[ ]:




