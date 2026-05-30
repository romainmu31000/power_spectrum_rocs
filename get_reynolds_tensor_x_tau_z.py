import numpy as np
import get_av_value_Lv3
import move_file_to_sub
import get_separation
import get_renolds_stress_tensor
import write_reynolds_tensor
import os
# Ghost layers are NOT excluded by default. (just in case we want to save if no save then ghost layer on dont cause problem)
# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. directory_path: full path to the file containing the .dat .
# 4. noghost: data-cube contains ghost layer or not? (5 layers on top and bottom)
# 5. no_av: remove the average speed for each cell of the datacube

def get_av_reynolds_tensor_x_tau_z(grid_name: str,vmod :str,directory_path :str,dir_save:str,remove_av_ui=True,save = True):
    separation = get_separation.get_separation()
    if remove_av_ui:
        av_ui = get_renolds_stress_tensor.get_av_ui_datacube(grid_name,vmod,directory_path,dir_save,False,save)#matrix with the av velocity in each cell
    else: av_ui = np.zeros((3,240,240,240))
    print("got the av_ui")
    av_reynolds_tensor = get_renolds_stress_tensor.get_av_renolds_tensor(grid_name,vmod,directory_path,dir_save,False,save,av_ui)
    write_reynolds_tensor.write_dat(os.path.join(dir_save,'reynolds_tensor.dat'),av_reynolds_tensor) 
    # move_file_to_sub.move_2_subfile(directory_path,'reynolds_tensor.dat',"reynolds_tensor",True)
    return av_reynolds_tensor