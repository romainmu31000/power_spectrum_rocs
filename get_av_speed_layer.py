import os
import numpy as np
from read_dat_1_vector import read_dat
from read_meshfile_Lv2 import read_meshfile
import get_separation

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

# Ghost layers are excluded by default.
# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. str_dir: full path of the .dat file.
# 4. noghost: data-cube contains ghost layer or not? (5 layers on top and bottom)
# 5. i the coordiante you want to average

def get_av_plan_x_z(grid_name: str, vmod: str, dat_path: str,noghost=True,i = 0):

    #Read coordinate.
    nx,ny,nz = get_nx_ny_nz(grid_name, vmod, noghost)
    data_cube = read_dat(grid_name, vmod, dat_path,noghost)
    if i == 0:
        data_cube = data_cube.x
    elif i == 1:
        data_cube = data_cube.y
    else:
        data_cube = data_cube.z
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
def get_av_x_z_t(grid_name: str, vmod: str, directory_path: str,noghost=True, i = 0):
    
    separation = get_separation.get_separation()
    dir_list = sorted(os.listdir(directory_path))
    list_av_value = []
    for ii in dir_list:
        #look for the .dat to know in which file there is actual data 
        if ii.endswith("ui.dat"):
            dat_path = directory_path+separation+ii
            list_av_value.append(get_av_plan_x_z(grid_name,vmod,dat_path,noghost,i))
    #here list_av_value is a list with a list of average of each .dat file so lists of lists
       
    return(list_av_value)
def get_av_plan_file(grid_name: str, vmod: str, directory_path: str,noghost = True,i = 0):
    
    av_each_file =  get_av_x_z_t(grid_name,vmod,directory_path,noghost,i)
    av_t = sum(av_each_file)/len(av_each_file)
    del av_each_file #clear memory
    return(av_t)
