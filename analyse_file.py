import time
import os
import get_reynolds_tensor_x_tau_z
import move_file_to_sub
import write_hav_multi_ss_Lv6
import reshape_datacube
import show_result_velocity
import extract_speed
import fit_curve
import run_patch_SSM
import glo_para_Lv0
import shutil
import get_gyre_data

# function that analyse the datas from a raw set of file and that return all the quantities required and a file ready to be used by gyre

def analyse_file(grid_name: str, vmod: str, dir_raw_data: str, dir_workplace: str, dir_save: str, amdl_path: str, fgong_path: str, gyre_dir: str, mesh_path: str):
    t0 = time.time()
    
    
    #initialise all the directories and variable name
    dir_save = os.path.join(dir_save,grid_name+vmod)
    glo_para_Lv0.glo_para(os.path.join(dir_workplace,'romainmu_save_test'),dir_raw_data,dir_save)
    dir_workplace_init_data = os.path.join(dir_workplace,'romainmu_script_test',grid_name+vmod)
    dir_workplace_analyzed_data = os.path.join(dir_workplace,'romainmu_save_test',grid_name+vmod)
    dir_workplace_remap = os.path.join(dir_workplace_analyzed_data,'remap_datacube')
    dir_workplace_ui = os.path.join(dir_workplace_analyzed_data,'remap_datacube','ui_datacubes')
    dir_save_lorentz = os.path.join(dir_save,'lorentz_fit',grid_name+vmod)
    dir_save_lorentz_x = os.path.join(dir_save,'lorentz_fit',grid_name+vmod,'ux_fit')
    dir_save_lorentz_y = os.path.join(dir_save,'lorentz_fit',grid_name+vmod,'uy_fit')
    dir_save_lorentz_z = os.path.join(dir_save,'lorentz_fit',grid_name+vmod,'uz_fit')
    dir_save_av = os.path.join(dir_save,'av_folder')
    amdl_path = os.path.join(amdl_path,grid_name+vmod)
    dir_gyre_init = os.path.join(gyre_dir,'gyre_init')
    dir_gyre_work = os.path.join(gyre_dir,grid_name+vmod)
    # reset in case a precedent run failed
    print("passed all file def part")
    #create all the folder needed for the analysis
    move_file_to_sub.make_path(dir_save)
    move_file_to_sub.make_path(dir_save_lorentz_z)
    move_file_to_sub.make_path(dir_save_lorentz_y)
    move_file_to_sub.make_path(dir_save_lorentz_x)
    move_file_to_sub.make_path(dir_save_lorentz)
    move_file_to_sub.make_path(amdl_path)
    move_file_to_sub.make_path(directory_path=dir_workplace_init_data)
    # move_file_to_sub.reset_machine(dir_workplace_init_data)
    move_file_to_sub.make_path(directory_path=os.path.join(dir_workplace,'romainmu_save'))
    move_file_to_sub.make_path(directory_path=dir_workplace_remap)
    move_file_to_sub.make_path(directory_path=dir_save_lorentz_z)
    move_file_to_sub.make_path(directory_path=dir_save_lorentz_x)
    print("passed all file creation part")
    #move the file to the workplace to keep the initial data intact (avoid to delete them by acccident or modify them)
    print("manage mesh file")
    # move_file_to_sub.move_2_ram(directory_path=dir_raw_data,newpath=dir_workplace_init_data)
    dir_workplace_init_data = dir_raw_data
    move_file_to_sub.move_mesh(directory_path=dir_workplace_init_data,newpath=dir_workplace_analyzed_data)
    shutil.copy2(mesh_path,dir_workplace_analyzed_data)
    
    
    
    
    # go from cartesian reference frame to lagrangian one + extract the speed 
    reshape_datacube.reshape_datafile(grid_name=grid_name,vmod=vmod,directory_path=dir_workplace_init_data,new_path=dir_workplace_analyzed_data)
    #save the reynolds stress tensor
    print("remap finished start to get the reynolds tensor")
    get_reynolds_tensor_x_tau_z.get_av_reynolds_tensor_x_tau_z(grid_name=grid_name,vmod=vmod,directory_path=dir_workplace_ui,dir_save=dir_save)
    #make a set of file with each speed componant (allow to analyse speed componant separatly)
    extract_speed.u_2_ui(grid_name=grid_name,vmod=vmod,dir_path=dir_workplace_ui)
    #make the averaged time power spectrum over one layer and save it
    show_result_velocity.visual_tau_x_z_f_mean(grid_name=grid_name,vmod=vmod,directory_file=dir_workplace_ui,directory_save=dir_save_lorentz)
    #fit this power spectrums to lorentzians
    fit_curve.fit(dir_save_lorentz_x,'x')
    fit_curve.fit(dir_save_lorentz_z,'z')
    #extract the power spectrum from each speed components 
    show_result_velocity.visual_k_f('z',grid_name=grid_name,vmod=vmod,directory_path=dir_workplace_ui,save_path=dir_save)
    show_result_velocity.visual_k_f('x',grid_name=grid_name,vmod=vmod,directory_path=dir_workplace_ui,save_path=dir_save)
    show_result_velocity.visual_k_f('y',grid_name=grid_name,vmod=vmod,directory_path=dir_workplace_ui,save_path=dir_save)
    #count the number of snapshot in the simulation 
    num_ss = sum(1 for f in os.listdir(dir_workplace_remap) if f.endswith("remap.dat"))
    #extract the averaged values
    write_hav_multi_ss_Lv6.write_hav_multi_ss(grid_name=grid_name,vmod=vmod,num_ss=num_ss,nc=100,dir_path=dir_raw_data,dir_save_path=dir_save_av)
    #run the patch on the amdl file to join 1D and 3D model
    run_patch_SSM.run_patch_SSM(grid_name=grid_name,vmod=vmod,num_ss=num_ss,av_data_dir = dir_save_av,dir_path=dir_raw_data,amdl_path = amdl_path, fgong_path = fgong_path, plot = True)
    
    get_gyre_data.get_gyre(dir_gyre_init,dir_gyre_work,amdl_path)
    # shutil.rmtree(dir_workplace_analyzed_data)
    # time.sleep(10)
    print("temps de simulation totale pour {}{} = {}h".format(grid_name,vmod,(time.time()-t0)/3600))
    