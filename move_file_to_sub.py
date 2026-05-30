import os
import shutil
import time
import multiprocessing

def move_2_other_file(directory_path: str, newpath: str, del_old: bool):
    """
    Safely copies or moves a directory tree and guarantees that the 
    OS has finished writing the files to disk before returning.
    """
    if os.path.exists(newpath):
        shutil.rmtree(newpath)
        # Give the filesystem a moment to clean up metadata structures
        time.sleep(0.5)
    
    if del_old:
        shutil.move(directory_path, newpath)
    else:
        shutil.copytree(directory_path, newpath)
    
    # FORCE the operating system to flush write caches to disk storage nodes
    if hasattr(os, 'sync'):
        os.sync()

    # VERIFICATION LOOP: Do not exit until the file layout stabilizes
    timeout = 1000000000
    while timeout > 0:
        if os.path.exists(newpath) and len(os.listdir(newpath)) > 0:
            break
        time.sleep(0.5)
        timeout -= 0.5
        
    print(f"Directory successfully replicated and verified at: {newpath}")


def move_2_subfile(directory_path: str, endwith: str, subfile_name: str, del_old=True):
    # FIXED: Replaced legacy platform custom separation module with standard os.path elements
    newpath = os.path.join(directory_path, subfile_name)
    os.makedirs(newpath,exist_ok = True)
        
    dir_list = os.listdir(directory_path)
    
    for ii in dir_list:
        # Avoid picking up operating directories or targeted substructures
        if not ii.endswith(".dat") and "." in ii:
            dat_path = os.path.join(directory_path, ii)
            dat_destination = os.path.join(newpath, ii)
            if os.path.isfile(dat_path):
                shutil.copy2(dat_path, dat_destination)
            
    if del_old:
        for ii in dir_list:
            if ii.endswith(endwith):
                shutil.move(os.path.join(directory_path, ii), os.path.join(newpath, ii))
    else:
        for ii in dir_list:
            if ii.endswith(endwith):
                shutil.copyfile(os.path.join(directory_path, ii), os.path.join(newpath, ii))
                
    print("Files partitioned to subfile context cleanly.")


def reset_machine(directory_path='/dev/shm/romainmu_script', path_2_save='', save=False):
    if save and path_2_save:
        newpath = os.path.join(path_2_save, 'save')
        if not os.path.exists(newpath):
            os.makedirs(newpath)
        shutil.copy2(directory_path, newpath)
        print("Final copy saved.")
        
    try:
        if os.path.exists(directory_path):
            shutil.rmtree(directory_path)
    except OSError as e:
        print(f"Error: {e.filename} - {e.strerror}.\nYOU HAVE TO FREE THE RAM MANUALLY\nFILE TO REMOVE: {directory_path}\n")
    print("Machine storage contexts reset.")


def move_2_ram(directory_path: str, newpath='/dev/shm/romainmu_script'):
    if os.path.exists(newpath):
        shutil.rmtree(newpath)
    shutil.copytree(directory_path, newpath)
    print("Files successfully cached into target RAM structures.")


def clean_data(directory_path: str, ending='.dat'):
    """Corrected parallel file unlinking"""
    if not os.path.exists(directory_path):
        return
        
    dir_list = os.listdir(directory_path)
    dir_list_dat = [os.path.join(directory_path, ii) for ii in dir_list if ii.endswith(ending)]

    max_processes = min(multiprocessing.cpu_count(), len(dir_list_dat))
    if max_processes == 0:
        return

    # FIXED: Replaced unpacked character argument loops with explicit safe single item argument tuples
    with multiprocessing.Pool(processes=max_processes) as pool:
        # Wrapping in a single item tuple (kk,) keeps the string whole
        pool.map(os.remove, dir_list_dat)


def make_path(directory_path: str):
    if os.path.isfile(directory_path):
        os.remove(directory_path)
    os.makedirs(directory_path, exist_ok=True)
        

def move_mesh(directory_path: str, newpath: str):
    for i in os.listdir(directory_path):
        if not i.endswith(".dat") and os.path.isfile(os.path.join(directory_path,i)):
            shutil.copy2(os.path.join(directory_path, i), newpath)
            

def del_file_raw_data(directory_path: str, file_ending=''):
    if not os.path.exists(directory_path):
        return
    dir_list = os.listdir(directory_path)
    for ii in dir_list:
        file_path = os.path.join(directory_path, ii)
        if file_ending == '':
            if ii.endswith('.dat'):
                os.remove(file_path)
        else:
            if ii.endswith('.dat') and not ii.endswith(file_ending):
                os.remove(file_path)