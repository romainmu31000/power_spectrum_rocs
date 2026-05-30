import move_file_to_sub
import time
import os
import analyse_file
import shutil
import subprocess

t0 = time.time()


#Comment on the file selection, the file being analysed are only the one with their mean in the mean folder from stagger (the one I'm generating a 1D from)
# and we have to get the 3D simulation too ! 
# if one condition not matched the folder is not analysed 


if __name__ == '__main__':
    from signal import signal, SIGPIPE, SIG_DFL
    signal(SIGPIPE,SIG_DFL)
    path_folder_all_data = '/g/data/y89/rm1634/stagger_grid_sample/stagger-grid'#/g/data/y89/rm1634/code_folder_test/stagger_grid/stagger-grid'
    dir_workplace = '/g/data/y89/rm1634/code_folder_test/folder_stagger_analysis'
    dir_save = '/g/data/y89/rm1634/code_folder_test/saved_data'
    gyre_dir = '/g/data/y89/rm1634/code_folder_test/useful_code_not_to_be_pushed/gyre_sample'
    amdl_path = '/g/data/y89/rm1634/code_folder_test/useful_code_not_to_be_pushed/amdl_test_run'
    mesa_dir = '/g/data/y89/rm1634/code_folder_test/mesa-r10000/star/test_suite'
    list_model_search = os.listdir(mesa_dir)
    list_model = os.listdir(path_folder_all_data)
    
    # Collect all task parameters
    tasks = []
    for ii in list_model:
        if ii[0]=='t' and ii[1]=='4':
            data_file = os.path.join(path_folder_all_data,ii)
            list_version = os.listdir(data_file)
            
            
            if ii[-4:]!='_new':
                for jj in list_version:
                    path_raw_data = os.path.join(path_folder_all_data,ii,jj)
                    if jj[0]=='v' and (os.path.isdir(path_raw_data) and len(jj)==3):
                        grid_name = ii
                        vmod = jj[1:]
                        fgong_path = None
                        list_doc = os.listdir(os.path.join(path_folder_all_data,ii,jj))
                        for kk in list_doc:
                            if kk[-6:]==vmod+'.msh': #grab the good version of the mesh file because multiple meshfile can be in the same folder
                                mesh_path = os.path.join(path_folder_all_data,ii,jj,kk)
                        for kk in list_model_search:
                            if kk[:9]==ii[:9]:
                                fgong_path = os.path.join(mesa_dir,kk,'best_model.fgong')
                                tasks.append([grid_name, vmod, path_raw_data, dir_workplace, dir_save, amdl_path, fgong_path, gyre_dir,mesh_path])
            
            
            else:
                                
                for jj in list_version:
                    path_raw_data = os.path.join(path_folder_all_data,ii,jj)
                    if jj[0]=='v' and len(jj)==3:
                        # print("{} {}".format(ii,jj))
                        grid_name = ii
                        vmod = jj[1:]
                        fgong_path = None
                        list_doc = os.listdir(os.path.join(path_folder_all_data,ii,jj))
                        for kk in list_doc:
                            if kk[-4:]=='.msh':
                                mesh_path = os.path.join(path_folder_all_data,ii,jj,kk)
                                if not os.path.exists(os.path.join(path_folder_all_data,ii,jj,grid_name+vmod+'.msh')):
                                    shutil.copy2(mesh_path,os.path.join(path_folder_all_data,ii,jj,grid_name+vmod+'.msh'))
                                mesh_path = os.path.join(path_folder_all_data,ii,jj,grid_name+vmod+'.msh')
                        for kk in list_model_search:
                            if kk[:9]==ii[:9]:
                                fgong_path = os.path.join(mesa_dir,kk,'best_model.fgong')
                                tasks.append([grid_name, vmod, path_raw_data, dir_workplace, dir_save, amdl_path, fgong_path, gyre_dir,mesh_path])
    for ii in tasks:
        for jj in range(len(ii)):
            ii[jj] ='"'+ii[jj]+'"'
            
        grid_name, vmod, path_raw_data, dir_workplace, dir_save, amdl_path, fgong_path, gyre_dir,mesh_path = ii
        with open('/g/data/y89/rm1634/code_folder_test/useful_code_not_to_be_pushed/qsub.python_analyse_data', 'r') as file:
            # read a list of lines into data
            data = file.readlines()

        
        data[30] = 'mpirun -np $PBS_NCPUS python3 -c "import sys; sys.path.insert(0, \'$PBS_JOBFS/useful_code_not_to_be_pushed\'); from analyse_file import analyse_file; analyse_file({},{},{},{},{},{},{},{},{})" > $PBS_JOBID.log\n'.format(grid_name, vmod, path_raw_data, dir_workplace, dir_save, amdl_path, fgong_path, gyre_dir, mesh_path)
        
        # and write everything back
        with open('/g/data/y89/rm1634/code_folder_test/useful_code_not_to_be_pushed/qsub.python_analyse_data', 'w') as file:
            file.writelines( data )
        # Establish environment dictionary tracking the cluster SDK setups
        custom_env = os.environ.copy()
        custom_env['MESASDK_ROOT'] = '/g/data/y89/rm1634/mesasdk_new'
        
        # Sequence evaluation together using an explicit location pointer (cwd)
        # The commands share execution tracking using standard sequential shell execution chains (&&)
        cmd_chain = "cd  /g/data/y89/rm1634/code_folder_test/useful_code_not_to_be_pushed && qsub qsub.python_analyse_data"
        folder = '/g/data/y89/rm1634/code_folder_test/useful_code_not_to_be_pushed'
        try:
            subprocess.run(cmd_chain, shell=True, cwd=folder, env=custom_env, check=True)
        except subprocess.CalledProcessError as e:
            print(f"PROBLEMOS Failure encountered during compilation/submission phase for ")
        time.sleep(0.01)

# first idea but doesnt work on HPC cause of the nodes.
# I go back to the old idea of job submiting jobs 

# def _worker_set_affinity_and_analyse(worker_id, args):
#     """Set CPU affinity (100 CPUs per worker) then call analyse_file."""
#     grid_name, vmod, path_raw_data, dir_workplace, dir_save, amdl_path, fgong_path, gyre_dir, mesh_path= args
#     cpus_per_proc = 100
#     try:
#         total_cpus = os.cpu_count() or 1
#         start = (worker_id * cpus_per_proc) % total_cpus
#         end = start + cpus_per_proc
#         cpu_set = set(range(start, min(end, total_cpus)))
#         if not cpu_set:
#             cpu_set = set(range(total_cpus))
#         try:
#             os.sched_setaffinity(0, cpu_set)
#             print(f"[worker {worker_id}] CPU affinity: {min(cpu_set)}-{max(cpu_set)}")
#         except AttributeError:
#             pass  # Windows or unsupported platform
#         except PermissionError:
#             pass  # insufficient privileges
#     except Exception:
#         pass  # any other error, proceed anyway
    
#     # return analyse_file.analyse_file(grid_name, vmod, path_raw_data, dir_workplace, dir_save, amdl_path, fgong_path, gyre_dir, mesh_path)


    # # Process tasks in parallel: max 50 concurrent workers, 100 CPUs each
    # max_workers = min(50, len(tasks)) if tasks else 0
    # if max_workers > 0:
    #     print(f"Processing {len(tasks)} tasks with {max_workers} workers (100 CPUs per worker)")
    #     # AFTER
    #     with NoDaemonPool(processes=max_workers) as pool:
    #         pool.starmap(_worker_set_affinity_and_analyse, enumerate(tasks))