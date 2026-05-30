import get_av_value_Lv3
import move_file_to_sub
import get_renolds_stress_tensor
import os
import multiprocessing

def reshape_datafile(grid_name:str, vmod:str, directory_path:str,new_path:str):
    get_av_value_Lv3.remap_CMD_file(grid_name, vmod, directory_path,False,True,False)
    # move_file_to_sub.del_file_raw_data(directory_path,'remap.dat')
    move_file_to_sub.move_2_subfile(directory_path,'remap.dat','remap_datacube',True)
    move_file_to_sub.move_2_other_file(directory_path+'/remap_datacube',new_path,True)
    # move_file_to_sub.reset_machine()
    directory_path = os.path.join(new_path)
    max_process = min(multiprocessing.cpu_count(),300)
    # Start each thread
    pool = multiprocessing.Pool(processes=max_process)
    args_iterable = [(grid_name, vmod, os.path.join(directory_path, ii), False, True)    for ii in os.listdir(directory_path) if ii.endswith("remap.dat")]
    pool.starmap(get_renolds_stress_tensor.get_ui_datacube, args_iterable)
    pool.close()
    pool.join()
    move_file_to_sub.clean_data(directory_path,'remap.dat')
    move_file_to_sub.move_2_subfile(directory_path,'_ui.dat',"ui_datacubes",True)