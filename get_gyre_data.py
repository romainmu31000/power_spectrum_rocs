import os
import shutil
import subprocess
import move_file_to_sub

def get_gyre(dir_gyre_init, dir_gyre_work, amdl_path):
    move_file_to_sub.move_2_other_file(
        directory_path=dir_gyre_init, 
        newpath=dir_gyre_work, 
        del_old=False
    )
    
    destination_amdl = os.path.join(dir_gyre_work, 'star.amdl')
    shutil.copy2(amdl_path, destination_amdl)
    if not os.path.exists(destination_amdl):
        raise FileNotFoundError(f"Critical error: {destination_amdl} was not written in time.")
    print(f"Structure ready. Executing GYRE binary in workspace: {dir_gyre_work}")
    custom_env = os.environ.copy()
    custom_env['MESASDK_ROOT'] = '/g/data/y89/rm1634/mesasdk_new'
    cmd_chain = "$GYRE_DIR/bin/gyre gyre.in"
    
    try:
        subprocess.run(
            cmd_chain, 
            shell=True, 
            cwd=dir_gyre_work, 
            env=custom_env, 
            check=True
        )
        print(f"GYRE run completed successfully for {os.path.basename(dir_gyre_work)}")
    except subprocess.CalledProcessError as e:
        print(f"GYRE execution crashed in {dir_gyre_work}. Error details: {e}")