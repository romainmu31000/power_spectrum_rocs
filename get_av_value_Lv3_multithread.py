import os
import numpy as np
import read_dat_Lv3
from read_meshfile_Lv2 import read_meshfile
import scipy.interpolate
import write_dat_Lv0
import get_separation
import threading

# def list_av_value_threading(grid_name,vmod,dat_path,str_output,noghost,directory_path,separation,ii):     
#     if ii.endswith(".dat"):
#         dat_path = directory_path+separation+ii
#         list_av_value.append(get_av_plan_x_z(grid_name,vmod,dat_path,str_output,noghost))


# Create vector class.
class vec(object):
    def __init__(self):
        self.x = 0
        self.y = 0
        self.z = 0

def get_nx_ny_nz(grid_name: str, vmod: str, noghost = True):
    dic_coord = read_meshfile(grid_name, vmod,'',noghost)
    nx = dic_coord['nx']
    nz = dic_coord['nz']
    ny = dic_coord['ny']
    return(nx,ny,nz)

def rewriting_threading(ii,directory_path,separation,grid_name,vmod,noghost,mhd,CMD_plan_av):
    #look for the .dat to know in which file there is actual data 
    if ii.endswith(".dat"):
        print(ii)
        dat_path = directory_path+separation+ii
        full_data_cube = read_dat_Lv3.read_dat(grid_name, vmod, dat_path,'all',noghost,mhd)
        full_data_cube = list(full_data_cube)
        
        for mm in range(len(full_data_cube)):
            
            if mm == 1 or mm == 5: #check if the element is a 3D vector or a scalar list 
                full_data_cube[mm].x = map_CMD_quantity(full_data_cube[mm].x,CMD_plan_av,True)
                full_data_cube[mm].y = map_CMD_quantity(full_data_cube[mm].y,CMD_plan_av,True)
                full_data_cube[mm].z = map_CMD_quantity(full_data_cube[mm].z,CMD_plan_av,True)
                
            else:   

                full_data_cube[mm] = map_CMD_quantity(full_data_cube[mm],CMD_plan_av,True)
        
        #now we have the reshape datacube for all quantity, just have to save it
        #save function not working atm 
        dat_path = directory_path+separation+ii[:-4]+'_remap.dat'
        #ecriture du dictionnaire pour ecrire le .dat 
        if not mhd :keys = ['density', 'momentum_density','internal_energy_density','temperature','internal_energy_per_mass']
        #internal energy density has the same value as the energy if we keep the lengh scale at 1Mm(then we have J/(Mm)^3
        else: keys = ['density', 'momentum_density','internal_energy_density','temperature','internal_energy_per_mass','magnetic_field']
        #creating the dictionary to save
        d = {}
        
        for oo in range(len(keys)):
            d[keys[oo]] = full_data_cube[oo]
        write_dat_Lv0.write_dat(dat_path, d, False)

# Ghost layers are excluded by default.
# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. str_dir: full path of the .dat file.
# 4. str_output: choice for output, e.g., 'density'. Default is all.
# 5. noghost: data-cube contains ghost layer or not? (5 layers on top and bottom)
def get_av_plan_x_z(grid_name: str, vmod: str, dat_path: str,str_output='density',noghost=True):
    #if not noghost: print('Warning: computing tau with ghost layers!')
    
    #Read coordinate.
    nx,ny,nz = get_nx_ny_nz(grid_name, vmod, noghost)
    data_cube = read_dat_Lv3.read_dat(grid_name, vmod, dat_path, str_output,noghost)
    
    #set of the column of data
    
    data_column = np.zeros(ny)
    for ii in range(ny):
        data_column[ii] = sum(sum(data_cube[:][ii][:]))/(nx*nz) #to be checked to optimize might slow down by a lot REMEMBER PYTHON HIGH LEVEL LANGUAGE NOT C LOW LEVEL
        
    #verification no error occured while doing the avg
    if True in np.isnan(data_column):
        print("error while doing the average, NAN in the data_cube ")
        return
    return data_column

#get the average of a quantity in a plan ((x,z) Stagger refential) and return a list with the quantities and the time
# Ghost layers are excluded by default.
# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. directory_path: full path to the file containing the .dat .
# 4. str_output: choice for output, e.g., 'density'. Default is all.
# 5. noghost: data-cube contains ghost layer or not? (5 layers on top and bottom)
def get_av_x_z_t(grid_name: str, vmod: str, directory_path: str,str_output='density',noghost=True):
    
    separation = get_separation.get_separation()
    dir_list = sorted(os.listdir(directory_path))
    list_av_value = []
    for ii in dir_list:
        #look for the .dat to know in which file there is actual data 
        if ii.endswith(".dat"):
            dat_path = directory_path+separation+ii
            list_av_value.append(get_av_plan_x_z(grid_name,vmod,dat_path,str_output,noghost))
    #here list_av_value is a list with a list of average of each .dat file so lists of lists
       
    return(list_av_value)

# def get_av_x_z_t(grid_name: str, vmod: str, directory_path: str,str_output='density',noghost=True):
    
#     separation = get_separation.get_separation()
#     dir_list = sorted(os.listdir(directory_path))
#     global list_av_value
#     list_av_value = []
#     max_threads = 120
#     # Start each thread
#     t = []
#     for ii in dir_list:
#         #look for the .dat to know in which file there is actual data 
#         if ii.endswith(".dat"):
#             dat_path = directory_path+separation+ii
#             if threading.active_count() <= max_threads:
#                 list_av_value_threading(grid_name,vmod,dat_path,str_output,noghost,directory_path,separation,ii)
#                 thread = threading.Thread(target=list_av_value_threading, args=(grid_name,vmod,dat_path,str_output,noghost,directory_path,separation,ii))
#                 thread.start()
#             else:
#                 thread.join()
#                 thread = threading.Thread(target=list_av_value_threading, args=(grid_name,vmod,dat_path,str_output,noghost,directory_path,separation,ii))
#                 thread.start()
#             t.append(thread)
#     for tt in t:
#         tt.join()
#     return(list_av_value)


#here we want to take the mean everyfile so we get quantity(ym) so we average over time
# Ghost layers are excluded by default.
# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. directory_path: full path to the file containing the .dat .
# 4. str_output: choice for output, e.g., 'density'. Default is all.
# 5. noghost: data-cube contains ghost layer or not? (5 layers on top and bottom)
def get_av_plan_file(grid_name: str, vmod: str, directory_path: str,str_output='density',noghost=True):
    
    av_each_file =  get_av_x_z_t(grid_name,vmod,directory_path,str_output,noghost)
    av_t = sum(av_each_file)/len(av_each_file)
    del av_each_file #clear memory
    return(av_t)

#function to get the av CMD on a plan over many snapshots
def get_CM_plan_file(grid_name: str, vmod: str, directory_path: str,noghost):
    av_density = get_av_plan_file(grid_name,vmod,directory_path,'density',noghost)
    av_CM = np.zeros(len(av_density))
    for ii in range(len(av_density)):
        av_CM[ii] = av_CM[ii-1] + av_density[ii]#*lenght of 1 step (1 Mm)
    return(av_CM)


#allow to create a datacube made of all CMD quantity

def get_CMD_datacube(grid_name: str, vmod: str, dat_path: str,noghost = True):
    #if not noghost: print('Warning: computing tau with ghost layers!')
    #Read coordinate.
    nx,ny,nz = get_nx_ny_nz(grid_name,vmod,noghost)
    data_cube = read_dat_Lv3.read_dat(grid_name, vmod, dat_path, 'density',noghost)
    data_cube_CMD = np.zeros((nx,ny,nz))
    for ii in range(ny):
        data_cube_CMD[:,ii,:] = data_cube_CMD[:,ii-1,:]+ data_cube[:,ii,:]
    
    return data_cube_CMD
    
#function to reconstruct a datacube with F(x,CMD,z) and then save it ? do we care ?    

#remap a specific data_cube and return it
def map_CMD_quantity(data_cube,CMD_plan_av, linear=True):

    size_data_cube = np.shape(data_cube)
    
    if size_data_cube == ():
        print("One data in the datacube is empty (no value in the datacube)")
        return
    
    new_ax_value = np.linspace(CMD_plan_av[0], CMD_plan_av[-1], len(CMD_plan_av))
    ny = size_data_cube[1]
    data_reshaped = data_cube.transpose(1, 0, 2).reshape(ny, -1)  # Shape: (ny, nx * nz)
    
    remap_data_cube = np.zeros((len(new_ax_value), size_data_cube[0], size_data_cube[2]))
    
    if linear:
        remapped_reshaped = np.interp(new_ax_value, CMD_plan_av, data_reshaped)
        remap_data_cube = remapped_reshaped.reshape(len(new_ax_value), size_data_cube[0], size_data_cube[2]).transpose(1, 0, 2)
    else:
        # Vectorized spline interpolation (fallback, still optimized)
        from scipy.interpolate import interp1d
        # Create interpolator for each column
        interp_funcs = [interp1d(CMD_plan_av, data_reshaped[:, i], kind='cubic', bounds_error=False, fill_value='extrapolate') 
                        for i in range(data_reshaped.shape[1])]
        # Apply to new_ax_value
        remapped_reshaped = np.array([func(new_ax_value) for func in interp_funcs]).T
        remap_data_cube = remapped_reshaped.reshape(len(new_ax_value), size_data_cube[0], size_data_cube[2]).transpose(1, 0, 2)
    
    return remap_data_cube



#remap a whole file at once
#careful if the noghost is on, then the size of the data cube change so the read_dat has to be changed
def remap_CMD_file(grid_name: str, vmod: str, directory_path: str,noghost=True,save = True, mhd = False):
    if save:
        noghost = False
    CMD_plan_av = get_CM_plan_file(grid_name, vmod, directory_path,noghost)
    return_list = [] # in case you dont save the save you can use this return function, use only on few .dat uses a lot of RAM
    
    separation = get_separation.get_separation()
    #saving this scale in a .txt file to be able to retrieve the data without having to recompute everything
    scale_path = '{}{}{}_{}_scale_remap.txt'.format(directory_path,separation,grid_name,vmod)
    f = open(scale_path,'w')
    
    for ii in np.linspace(CMD_plan_av[0],CMD_plan_av[-1],len(CMD_plan_av)): #we save the new scale as now it is not 1Mm per y but x amount of CMD
        f.write('{}\n'.format(ii))
    f.close()
    #starting the remap of each .dat in the file        
    dir_list = sorted(os.listdir(directory_path))
    max_threads = 100
    # Start each thread
    t = []
    for ii in dir_list:
        
            if threading.active_count() <= max_threads:
                thread = threading.Thread(target=rewriting_threading, args=(ii,directory_path,separation,grid_name,vmod,noghost,mhd,CMD_plan_av))
                thread.start()
            else:
                thread.join()
                thread = threading.Thread(target=rewriting_threading, args=(ii,directory_path,separation,grid_name,vmod,noghost,mhd,CMD_plan_av))
                thread.start()
            t.append(thread)
    for tt in t:
        tt.join()
        
    return(return_list)
