import os
import platform
import numpy as np
from read_meshfile_Lv2 import read_meshfile
import get_av_value_Lv3
import write_dat_1_vector_Lv0
import read_dat_1_vector
import read_dat_Lv3
import multiprocessing
import write_dat_1_vector_Lv0
import write_reynolds_tensor
class vec(object):
    def __init__(self):
        self.x = 0
        self.y = 0
        self.z = 0
##### if you want to save, save the whole datacube with the ghost layer otherwise reading program will be lost as the datacube changed shape without changing the mesh file

# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. str_dir: full path of the .dat file.
# 4. noghost: data-cube contains ghost layer or not? (5 layers on top and bottom)
# 5. save: save the vector datacube in the file (name format is .dat name+_ui)
def get_ui_datacube(grid_name: str, vmod: str, dat_path: str,noghost = True,save = True,del_remap = False):
    # Create vector class.

    if save:
        noghost = False
    full_data_cube = read_dat_Lv3.read_dat(grid_name, vmod, dat_path,'all',noghost,False) 
    ui = vec()
    ui.x = np.divide(full_data_cube[1].x,full_data_cube[0])
    ui.y = np.divide(full_data_cube[1].y,full_data_cube[0])
    ui.z = np.divide(full_data_cube[1].z,full_data_cube[0])
    #convertion from computer units to CGS (see Notations and Units document)
    ui.x *= 10**6
    ui.y *= 10**6
    ui.z *= 10**6
    full_data_cube = list(full_data_cube)
    full_data_cube[1] = ui
    del full_data_cube
    dat_path = dat_path[:-4]+'_ui.dat'
    write_dat_1_vector_Lv0.write_dat(dat_path, ui)

    return ui

#return a nx,ny,nz,3,3 matrix (datacube with reynolds tensor) 
def get_reynolds_tensor_snapshot(grid_name,vmod,dat_path,noghost = True,av_ui_2_remove = np.zeros((240,240,240,3))):
    
    ui = read_dat_1_vector.read_dat(grid_name,vmod,dat_path,False)
    directory_path = dat_path
    while directory_path[-1] != '/' or directory_path == dat_path:
        directory_path = directory_path[:-1]
    nx,ny,nz = get_av_value_Lv3.get_nx_ny_nz(grid_name, vmod,directory_path, noghost)
    ui.x = np.subtract(ui.x,av_ui_2_remove[0,:,:,:])
    ui.y = np.subtract(ui.y,av_ui_2_remove[1,:,:,:])
    ui.z = np.subtract(ui.z,av_ui_2_remove[2,:,:,:])
    data_cube_reynolds_tensor = np.zeros((nx,ny,nz,3,3))
    data_cube_reynolds_tensor[:,:,:,0,1] = data_cube_reynolds_tensor[:,:,:,1,0] = np.multiply(ui.x[:,:,:],ui.y[:,:,:])
    data_cube_reynolds_tensor[:,:,:,0,2] = data_cube_reynolds_tensor[:,:,:,2,0] = np.multiply(ui.x[:,:,:],ui.z[:,:,:])
    data_cube_reynolds_tensor[:,:,:,1,2] = data_cube_reynolds_tensor[:,:,:,2,1] = np.multiply(ui.z[:,:,:],ui.y[:,:,:])
    data_cube_reynolds_tensor[:,:,:,0,0] = np.multiply(ui.x[:,:,:],ui.x[:,:,:])
    data_cube_reynolds_tensor[:,:,:,1,1] = np.multiply(ui.y[:,:,:],ui.y[:,:,:])
    data_cube_reynolds_tensor[:,:,:,2,2] = np.multiply(ui.z[:,:,:],ui.z[:,:,:])
    return data_cube_reynolds_tensor 

#return a matrix datacube of the average reynolds tensor of all .dat in the file (value of (km/s)^2)
# Ghost layers are NOT excluded by default. (just in case we want to save if no save then ghost layer on dont cause problem)
# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. directory_path: full path to the file containing the .dat .
# 4. noghost: data-cube contains ghost layer or not? (5 layers on top and bottom)
# 5. save_ui: save the ui datacube for each file
def get_av_renolds_tensor(grid_name: str,vmod :str,directory_path :str,dir_save:str,noghost = False,save_ui = False,av_ui_2_remove = np.zeros((3,240,240,240))):
    if save_ui:
        noghost = False
    #checking os for the path 
    #should make a function find.dat file
    exploitation_sys = platform.system()#maybe stock this value somewhere you can grab it without having to test everytime -> dans glo_para_Lv0 demander a yixiao
    dat_file_counter = 0
    if exploitation_sys == 'Windows': separation = r'\\'
    else: separation = r'/'
    dir_list = sorted(os.listdir(directory_path))
    # Filter for remap files
    remap_files = [ii for ii in dir_list if ii.endswith("ui.dat")]
    nb_dat_in_file = len(remap_files)
    
    # Initialize output arrayget
    if noghost:
        list_tensor = np.zeros((240, 230, 240, 3, 3))
    else :
        list_tensor = np.zeros((240, 240, 240, 3, 3))
    
    # Prepare arguments for multiprocessing
    tour = 0
    for idx, ii in enumerate(remap_files):
        dat_path = directory_path + separation + ii
        tour += 1
        list_tensor = np.add(list_tensor,get_reynolds_tensor_snapshot(grid_name,vmod,dat_path,noghost,av_ui_2_remove))

    list_tensor = list_tensor/tour
    if save_ui:
        write_reynolds_tensor.write_dat(os.path.join(dir_save,'av_reynolds_tensor.dat'),list_tensor)
    return list_tensor

def get_av_ui_datacube(grid_name: str,vmod :str,directory_path :str,dir_save:str,noghost = False,save_ui = False):
            
    if save_ui:
        noghost = False
    #checking os for the path 
    #should make a function find.dat file
    exploitation_sys = platform.system() #maybe stock this value somewhere you can grab it without having to test everytime -> dans glo_para_Lv0 demander a yixiao
    if exploitation_sys == 'Windows': separation = r'\\'
    else: separation = r'/'
    dir_list = sorted(os.listdir(directory_path))
    msh_path = os.path.join(directory_path,grid_name+vmod+'.msh')
    dic_coord = read_meshfile(grid_name=grid_name,vmod=vmod,msh_path=msh_path,noghost=noghost)
    remap_files = [ii for ii in dir_list if ii.endswith("_ui.dat")]
    nb_dat_in_file = len(remap_files)
    av_ui = np.zeros((3,dic_coord['nx'],dic_coord['ny'],dic_coord['nz']))
    # Prepare arguments for multiprocessing
    tasks = []
    for idx, ii in enumerate(remap_files):
        dat_path = directory_path + separation + ii
        tasks.append((grid_name,vmod,dat_path,False))
    # Multiprocess reading
    with multiprocessing.Pool(processes=min(multiprocessing.cpu_count(),300)) as pool:
        results = pool.starmap(read_dat_1_vector.read_dat_2, tasks)
    
    print("preparing for the mean")
    
    all_snapshots = np.array(results)
    av_ui = np.mean(all_snapshots, axis=0)
    if save_ui:
        ui = vec()
        ui.x = av_ui[0]
        ui.y = av_ui[1]
        ui.z = av_ui[2]
        write_dat_1_vector_Lv0.write_dat(os.path.join(dir_save,'av_ui.dat'),ui)
    return av_ui