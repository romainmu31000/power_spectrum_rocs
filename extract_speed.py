import read_dat_1_vector
import write_dat_1_scalar_Lv0
import os
import multiprocessing
import move_file_to_sub
import read_dat_Lv3
def multiprocess_writting_scalar(grid_name, vmod, dat_path):
    dat = read_dat_Lv3.read_dat(grid_name, vmod, dat_path, noghost=False,str_output='density')
    if os.path.exists(dat_path):
        os.remove(dat_path)
    base_path = dat_path[:-5] 
    write_dat_1_scalar_Lv0.write_dat_1_scalar_Lv0(f"{base_path}_density.dat", dat)

def multiprocess_writting_vector(grid_name, vmod, dat_path):
    dat = read_dat_1_vector.read_dat(grid_name, vmod, dat_path, noghost=False)
    if os.path.exists(dat_path):
        os.remove(dat_path)
    base_path = dat_path[:-5] 
    write_dat_1_scalar_Lv0.write_dat_1_scalar_Lv0(f"{base_path}x.dat", dat.x)
    write_dat_1_scalar_Lv0.write_dat_1_scalar_Lv0(f"{base_path}y.dat", dat.y)
    write_dat_1_scalar_Lv0.write_dat_1_scalar_Lv0(f"{base_path}z.dat", dat.z)

def u_2_ui(grid_name: str, vmod: str, dir_path: str,separate_file = True):
    dir_list = sorted(os.listdir(dir_path))
    remap_files = [os.path.join(dir_path, ii) for ii in dir_list if ii.endswith("ui.dat")]
    tasks = [(grid_name, vmod, path) for path in remap_files]
    num_processors = min(multiprocessing.cpu_count(),300)
    with multiprocessing.Pool(processes=num_processors) as pool:
        pool.starmap(multiprocess_writting_vector, tasks)
    # if separate_file:
    #     move_file_to_sub.move_2_subfile(dir_path,"x.dat","ux", del_old = True)
    #     move_file_to_sub.move_2_subfile(dir_path,"y.dat","uy", del_old = True)
    #     move_file_to_sub.move_2_subfile(dir_path,"z.dat","uz", del_old = True)
        
def extract_density(grid_name: str, vmod: str, dir_path: str,separate_file = True):
    dir_list = sorted(os.listdir(dir_path))
    remap_files = [os.path.join(dir_path, ii) for ii in dir_list if ii.endswith("ui.dat")]
    tasks = [(grid_name, vmod, path) for path in remap_files]
    num_processors = min(multiprocessing.cpu_count(),300)
    with multiprocessing.Pool(processes=num_processors) as pool:
        pool.starmap(multiprocess_writting_scalar, tasks)
    if separate_file:
        move_file_to_sub.move_2_subfile(dir_path,"x.dat","ux", del_old = True)