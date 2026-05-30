import os
import multiprocessing
import numpy as np
import read_dat_Lv3
from read_meshfile_Lv2 import read_meshfile
import scipy.interpolate
import write_dat_Lv0
import get_separation
import read_meshfile_Lv2
# Create vector class.
class vec(object):
    def __init__(self):
        self.x = 0
        self.y = 0
        self.z = 0
        
def rewriting_process(ii,directory_path,separation,grid_name,vmod,noghost,mhd,CMD_plan_av):
    #look for the .dat to know in which file there is actual data 
    if ii.endswith(".dat"):
        dat_path = directory_path+separation+ii
        full_data_cube = read_dat_Lv3.read_dat(grid_name, vmod, dat_path,'all',noghost,mhd)
        full_data_cube = list(full_data_cube)
        
        for mm in range(len(full_data_cube)):
            
            if mm == 1 or mm == 5: #check if the element is a 3D vector or a scalar list 
                full_data_cube[mm].x = map_CMD_quantity(full_data_cube[mm].x,CMD_plan_av,False)
                full_data_cube[mm].y = map_CMD_quantity(full_data_cube[mm].y,CMD_plan_av,False)
                full_data_cube[mm].z = map_CMD_quantity(full_data_cube[mm].z,CMD_plan_av,False)
                
            else:   

                full_data_cube[mm] = map_CMD_quantity(full_data_cube[mm],CMD_plan_av,False)
        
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
        
def get_nx_ny_nz(grid_name: str, vmod: str, dat_path:str, noghost = True):
    mesh_path = os.path.join(dat_path,grid_name+vmod+'.msh')
    dic_coord = read_meshfile(grid_name=grid_name, vmod=vmod,noghost=noghost,msh_path=mesh_path)
    nx = dic_coord['nx']
    nz = dic_coord['nz']
    ny = dic_coord['ny']
    return(nx,ny,nz)

# Ghost layers are excluded by default.
# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. str_dir: full path of the .dat file.
# 4. str_output: choice for output, e.g., 'density'. Default is all.
# 5. noghost: data-cube contains ghost layer or not? (5 layers on top and bottom)
def get_av_plan_x_z(grid_name: str, vmod: str, dat_path: str,str_output='density',noghost=True):

    #Read coordinate.
    mesh_path = dat_path
    while mesh_path[-1] != '/' or mesh_path == dat_path:
        mesh_path = mesh_path[:-1]
 
    nx,ny,nz = get_nx_ny_nz(grid_name, vmod,mesh_path, noghost)
    data_cube = read_dat_Lv3.read_dat(grid_name, vmod, dat_path, str_output,noghost)
    
    #set of the column of data
    
    data_column = np.zeros(ny)
    data_column = np.mean(data_cube, axis=(0, 2))

    return data_column

#get the average of a quantity in a plan ((x,z) Stagger refential) and return a list with the quantities and the time
# Ghost layers are excluded by default.
# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. directory_path: full path to the file containing the .dat .
# 4. str_output: choice for output, e.g., 'density'. Default is all.
# 5. noghost: data-cube contains ghost layer or not? (5 layers on top and bottom)
def multiprocess_get_file(grid_name,vmod,dat_path,str_output,noghost,d):
    return d,read_dat_Lv3.read_dat(grid_name,vmod,dat_path,str_output,noghost)

def get_av_x_z_t(grid_name: str, vmod: str, directory_path: str,str_output='density',noghost=True):
    
    separation = get_separation.get_separation()
    dir_list = sorted(os.listdir(directory_path))
    max_processes = min(multiprocessing.cpu_count(),300)
    pool = multiprocessing.Pool(processes=max_processes)
    manager = multiprocessing.Manager()
    
    for ii in dir_list:
        #look for the .dat to know in which file there is actual data 
        if ii.endswith("_ui.dat"):
            nb_dat_in_file += 1
    nx,ny,nz = get_nx_ny_nz(grid_name,vmod,directory_path,noghost)
            
    remap_files = [ii for ii in dir_list if ii.endswith(".dat")]
    nb_dat_in_file = len(remap_files)
    
    # Initialize output array
    list_snapshot = np.zeros((nb_dat_in_file, nx, ny, nz),dtype=np.complex128)
    
    # Prepare arguments for multiprocessing
    tasks = []
    for idx, ii in enumerate(remap_files):
        dat_path = directory_path + separation + ii
        tasks.append((grid_name,vmod,dat_path,str_output,noghost,idx))
    
    # Multiprocess reading
    max_processes = min(multiprocessing.cpu_count(),300)
    with multiprocessing.Pool(processes=max_processes) as pool:
        results = pool.starmap(multiprocess_get_file, tasks)

    # Populate array from results
    for idx, density in results:
        list_snapshot[idx, :, :, :] = density
        
    return(list_snapshot)

#here we want to take the mean everyfile so we get quantity(ym) so we average over time
# Ghost layers are excluded by default.
# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. directory_path: full path to the file containing the .dat .
# 4. str_output: choice for output, e.g., 'density'. Default is all.
# 5. noghost: data-cube contains ghost layer or not? (5 layers on top and bottom)

def get_av_plan_file(grid_name: str, vmod: str, directory_path: str,str_output='density',noghost=True):
    av_each_file =  get_av_x_z_t(grid_name,vmod,directory_path,str_output,noghost)
    av_t = np.mean(av_each_file,axis=0)
    return(av_t)

#function to get the av CMD on a plan over many snapshots
def get_CM_plan_file(grid_name: str, vmod: str, directory_path: str,noghost):
    av_density = get_av_plan_file(grid_name,vmod,directory_path,'density',noghost)
    av_CM = np.zeros(np.shape(av_density))
    separation = get_separation.get_separation()
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=False, choice='detailed',msh_path=directory_path+separation+grid_name+vmod+'.msh')['ydn']
    lenght_datacube = lenght_datacube * 10**8 #convertion to cgs
    for ii in range(len(lenght_datacube)-1):
        av_CM[:,ii,:] = av_CM[:,ii-1,:] + av_density[:,ii,:]*abs(lenght_datacube[ii+1]-lenght_datacube[ii])#*lenght of 1 step
    av_CM[:,-1,:] = av_CM[:,-2,:] + av_density[:,-1,:]*abs(lenght_datacube[-2]-lenght_datacube[-1])
    return(av_CM)

#function to reconstruct a datacube with F(x,CMD,z) and then save it ? do we care ?    

def map_CMD_quantity(data_cube,CMD_plan_av, linear=False):
    new_CMD_value = np.linspace(0,np.max(CMD_plan_av[:,-1,:]),CMD_plan_av.shape[1])
    y_axis = CMD_plan_av
    size_data_cube = np.shape(data_cube)
    
    if size_data_cube == ():
        print("one data in the datacube is empty (no value in the datacube)")
        return
    derivee = np.zeros(size_data_cube[1])
    if linear:
        derivee = np.zeros(size_data_cube[1])
        scale = CMD_plan_av[1:] - CMD_plan_av[:-1]
        scale = np.array(list(np.concatenate((scale, [scale[-1]])))*size_data_cube[0]*size_data_cube[2])
        derivee = np.zeros((size_data_cube[0], size_data_cube[1], size_data_cube[2]))
        derivee[:,:-1,:] = (data_cube[:, 1:, :] - data_cube[:, :-1, :])
        derivee[:,-1,:] = derivee[:,-2,:]
        derivee = np.reshape(derivee,size_data_cube[0]*size_data_cube[1]*size_data_cube[2])
        derivee = np.divide(derivee, scale)
        derivee = np.reshape(derivee,size_data_cube)
        for ii in range(size_data_cube[1]):
            data_cube[:,ii,:] = data_cube[:,ii,:]+(CMD_plan_av[ii]-new_CMD_value[ii])*derivee[:,ii,:]
        # for ii in range(size_data_cube[0]):
        #     for kk in range(size_data_cube[2]):
        #         # Linear interpolation.
        #         data_cube[ii,:,kk] = np.interp(new_ax_value,y_axis,data_cube[ii,:,kk])
                
    else:
        for ii in range(size_data_cube[0]):
            for kk in range(size_data_cube[2]):
                # k=3 specifies a cubic spline; s=0 enforces interpolation.
                func = scipy.interpolate.splrep(y_axis[ii,:,kk], data_cube[ii,:,kk], s=0)
                data_cube[ii,:,kk] = scipy.interpolate.splev(new_CMD_value, func)
    return(data_cube)


#remap a whole file at once
#careful if the noghost is on, then the size of the data cube change so the read_dat has to be changed
def remap_CMD_file(grid_name: str, vmod: str, directory_path: str,noghost=True,save = True, mhd = False):
    if save:
        noghost = False
    CMD_av = get_CM_plan_file(grid_name, vmod, directory_path,noghost)
    separation = get_separation.get_separation()
    #saving this scale in a .txt file to be able to retrieve the data without having to recompute everything
    scale_path = '{}{}{}_{}_scale_remap.txt'.format(directory_path,separation,grid_name,vmod)
    f = open(scale_path,'w')
    
    for ii in np.linspace(CMD_av[0,0,0],CMD_av[0,-1,0],len(CMD_av)): #we save the new scale as now it is not 1Mm per y but x amount of CMD
        f.write('{}\n'.format(ii))
    f.close()
    #starting the remap of each .dat in the file        
    dir_list = sorted(os.listdir(directory_path))
    max_process = min(multiprocessing.cpu_count(),300)
    dir_list_dat = [ii for ii in dir_list if ii.endswith('.dat')]
    args_list = [(ii, directory_path, separation, grid_name, vmod, noghost, mhd, CMD_av) for ii in dir_list_dat]
    pool = multiprocessing.Pool(processes=max_process)
    pool.starmap(rewriting_process, args_list)
    pool.close()
    pool.join()