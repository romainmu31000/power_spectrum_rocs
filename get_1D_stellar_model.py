import os
import re
import csv
import time
import h5py
import f90nml
import subprocess
import numpy as np
import multiprocessing

# Custom user module imports
import glo_phys_const_Lv0
import load_av_data_Lv0
import move_file_to_sub
import get_3D_match_point_Lv0
import write_Stagger_htav_hdf5_Lv0
import interp_alpha_Lv1

def parse_stellar_data(file_path):
    """
    Reads a stellar model file and returns a dictionary of dictionaries.
    Format assumed: id temperature gravity metallicity is_valid comment
    """
    stellar_catalog = {}
    list_id_stagger = []

    with open(file_path, 'r') as file:
        for i, line in enumerate(file, start=1):
            if i == 1:
                continue  # Skip header line
            
            line = line.strip()
            if not line or line.startswith('#'):
                continue
                
            parts = line.split()
            if len(parts) >= 4: 
                model_id = parts[0]
                list_id_stagger.append(model_id)
                
                # Guard against unexpected 'None' strings in the data catalog
                stellar_catalog[model_id] = {
                    "Teff": float(parts[2]) if parts[1] != 'None' else None,
                    "Teff_sigma": float(parts[3]) if parts[1] != 'None' else None,
                    "logg": float(parts[4]) if parts[2] != 'None' else None,
                    "FeH": float(parts[5]) if parts[3] != 'None' else None,
                }
    return stellar_catalog, list_id_stagger


def get_value_matchdef(num_ss: int, av_data_dir: str):
    dic_info = write_Stagger_htav_hdf5_Lv0.get_info()
    if av_data_dir[:4]=='t57':
        av_data_dir= av_data_dir[:3]+'77'+av_data_dir[5:]
    # Open HDF5 dataset safely using a context manager
    with h5py.File(av_data_dir, 'r') as h5f:
        cut_ss = num_ss
        tav = True
        simulation_unit = True
        dic_av = {}
        lst_quan = ['ym', 'T', 'rho', 'Pther', 'Pturb', 'Ptot', 'grad_ad', 'Gamma_ad']
        choice = 'hav'
        
        for quan in lst_quan:
            temp = h5f[f"{choice}/{quan}"][()]
            
            # Select the first cut_ss snapshots
            if cut_ss != 0:
                if not (choice == 'hav' and quan == 'ym'): 
                    temp = temp[:cut_ss, :]
            
            # Compute Time-average across axis 0
            if tav and not (choice == 'hav' and quan == 'ym') and not (choice == 'tauRav' and quan == 'tauRoss'): 
                temp = temp.mean(axis=0)
                 
            # Convert back to simulation units
            if simulation_unit: 
                temp = temp / dic_info[quan]['convert_from_simu_to_cgs']
            
            dic_av[quan] = temp
    
    dic_tav_3D = dic_av
    tav_rho = dic_tav_3D['rho']

    dic_match_info = get_3D_match_point_Lv0.get_3D_match_point(
        model_name='en sen fiche hihi', 
        dic_tav_3D=dic_tav_3D, 
        info_1D3D=False, 
        plot=False
    )

    # Index, pressures, and density at 3D matching point conversion
    index_3D_mp = dic_match_info['index_mp']
    Pther_3D_mp = dic_match_info['Pther_mp'] * 1e+5
    
    return dic_tav_3D['T'][index_3D_mp], Pther_3D_mp
    

def init_metallicity_value(path: str):
    metallicity = {}
    with open(path, mode='r', newline='') as file:
        csv_reader = csv.reader(file)
        for row in csv_reader:
            if not row:
                continue
            metallicity[row[0]] = row[1:]
    return metallicity


def init_task(T: int, logg: float, metallicity: list, index: float, num_ss: int,
              init_folder_path: str, dir_workspace: str, path_av_file: str, i: str, dir_alpha_table: str):
    folder_work = os.path.join(dir_workspace, i[0:-9])
    file_search = os.path.join(folder_work, "inlist_astero_search_controls")
    file_inlist = os.path.join(folder_work, "inlist_mesa")
    
    # Establish work directories and transfer base assets
    move_file_to_sub.make_path(folder_work)
    print(folder_work)
    move_file_to_sub.move_2_other_file(init_folder_path, folder_work, del_old=False)
    
    # Block loop until filesystem completes registration (Fixes cluster file-sync lag)
    timeout = 10
    while not os.path.exists(file_search) and timeout > 0:
        time.sleep(0.5)
        timeout -= 0.5

    T_mean_match, Pther_match = get_value_matchdef(num_ss=int(num_ss), av_data_dir=path_av_file)
    T_mean_match = int(T_mean_match)
    Pther_match = int(Pther_match)
    # Solar constants
    Z_sol = 0.0139  # Asplund 2020 value
    Y_sol = 0.2423
    X_sol = 1 - Z_sol - Y_sol
    log10_solar_surface_FeH = -1.26377877866
    # Process inputs cleanly as numeric variants
    metallicity[-1] = float(metallicity[-1])
    metallicity[-2] = float(metallicity[-2])
    metallicity[-3] = float(metallicity[-3])
    logg = float(logg)
    factor = 1.8415687832096248/1.98#factor determined by the ration from magic 2015 and the one obtained with our physical pre set on the sun (approx but still better than nothing)
    alpha = factor * interp_alpha_Lv1.interp_alpha(dir_alpha_table, new_Teff=T, new_logg=logg, new_FeH=float(index), calib='alpha_sbot')
    
    # Read Namelist
    nml = f90nml.read(file_search)
    # Inject variables into astero_search_controls context
    nml['astero_search_controls']['Z_div_X_solar'] = metallicity[-1] / X_sol
    nml['astero_search_controls']['Teff_target'] = T
    nml['astero_search_controls']['Teff_sigma'] = T / 500
    nml['astero_search_controls']['logg_target'] = logg 
    nml['astero_search_controls']['logg_sigma'] = logg / 1000
    nml['astero_search_controls']['surface_Z_div_X_target'] = metallicity[-1] / metallicity[-3]
    nml['astero_search_controls']['surface_z_div_x_sigma'] = metallicity[-1] / (100 * metallicity[-3])
    nml['astero_search_controls']['include_FeH_in_chi2_spectro'] = False
    nml['astero_search_controls']['include_surface_He_in_chi2_spectro'] = True
    nml['astero_search_controls']['surface_He_target'] = metallicity[-2]
    nml['astero_search_controls']['surface_He_sigma'] = metallicity[-2]/1000
    nml['astero_search_controls']['FeH_target'] = float(np.log(metallicity[-1] * X_sol / (metallicity[-3] * Z_sol)))
    nml['astero_search_controls']['my_var1_target'] = T_mean_match 
    nml['astero_search_controls']['my_var1_sigma'] = T_mean_match / 500 
    nml['astero_search_controls']['first_alpha'] = alpha
    nml['astero_search_controls']['vary_mass'] = True
    nml['astero_search_controls']['vary_f_ov'] = False
    nml['astero_search_controls']['vary_alpha'] = False
    nml['astero_search_controls']['vary_Y'] = True
    nml['astero_search_controls']['vary_FeH'] = True
    nml['astero_search_controls']['best_model_fgong_filename'] = f"best_fgong.data"
    nml['astero_search_controls']['simplex_output_filename'] = f"simplex_results.data"
    nml['astero_search_controls']['simplex_itermax'] = 500
    nml['astero_search_controls']['search_type'] = 'simplex'    
    nml['astero_search_controls']['simplex_fcn_calls_max'] = 100000
    
    # FIXED: String trailing space keys fixed so Fortran compiles successfully
    nml['astero_search_controls']['write_fgong_for_best_model'] = True
    nml['astero_search_controls']['simplex_chi2_tol'] = 0.001
    
    # FIXED: Extracted as float instead of string to prevent string-literal quoting in namelist
    first_FeH_guess = 10**(index + log10_solar_surface_FeH)
    nml['astero_search_controls']['first_FeH'] = float(first_FeH_guess)
    nml['astero_search_controls']['first_Y'] = float(metallicity[2])
    
    nml['astero_search_controls']['min_age_limit'] = 1000
    nml['astero_search_controls']['min_mass'] = 0.3
    nml['astero_search_controls']['max_mass'] = 5
    nml['astero_search_controls']['lnuc_div_l_limit'] = 0.1 
    nml['astero_search_controls']['chi2_relative_increase_limit'] = 2
    nml['astero_search_controls']['limit_num_chi2_too_big'] = 2000
    
    nml.write(file_search, force=True)
    
# Update base target inlist_mesa parameters
    nml_mesa = f90nml.read(file_inlist)
    nml_mesa['star_job']['filename_for_profile_when_terminate'] = 'terminate_file'
    nml_mesa['star_job']['eos_file_prefix'] = 'free'
    
    # We will NOT use f90nml to set x_ctrl(1) because it struggles with duplicates.
    # We will handle it perfectly in the sanitizer below.
    nml_mesa.write(file_inlist, force=True)

# =========================================================================
    # NUCLEAR OPTION: Bypass f90nml entirely for inlist_mesa to ensure safety
    # =========================================================================
    
    # Read the template file directly
    with open(file_inlist, 'r', encoding='utf-8') as f:
        content = f.read()

    # 1. NUKE ALL INVISIBLE GREMLINS (Windows carriage returns & web spaces)
    content = content.replace('\r\n', '\n').replace('\r', '\n')
    content = content.replace('\xa0', ' ').replace('\u00A0', ' ')

    # 2. UPDATE VARIABLES USING REGEX (Finds them regardless of current spacing)
    import re
    content = re.sub(r'filename_for_profile_when_terminate\s*=\s*\.\w+\.', 
                     'filename_for_profile_when_terminate = .false.', content)
    
    content = re.sub(r"eos_file_prefix\s*=\s*['\"]\w+['\"]", 
                     "eos_file_prefix = 'free'", content)

    # 3. DESTROY DUPLICATES AND INJECT x_ctrl(1)
    # This deletes EVERY instance of x_ctrl(1) in the file
    content = re.sub(r'[ \t]*x_ctrl\(1\)\s*=\s*[0-9.]+\n', '\n', content)
    # This injects your calculated value exactly once, right under &controls
    content = content.replace('&controls\n', f'&controls\n    x_ctrl(1) = {Pther_match}\n')

    # 4. PACK THE CLOSING SLASHES (Removes any blank lines right before a '/')
    content = re.sub(r'\n\s*\n/', '\n/', content)

    # Write the file back out enforcing strict Linux line endings (\n) and pure ASCII
    with open(file_inlist, 'w', encoding='ascii', newline='\n') as f:
        f.write(content)
        
# =========================================================================
    # THE GUILLOTINE: Forcefully split fused namelist blocks
    # =========================================================================
    with open(file_inlist, 'r', encoding='utf-8') as f:
        content = f.read()

    # If the text got fused at ANY point, this chops it apart and formats it cleanly
    content = content.replace('.false.&controls', '.false.\n/\n\n&controls')
    content = content.replace('.true.&controls', '.true.\n/\n\n&controls')
    
    # Write it back out with strict Linux line endings
    with open(file_inlist, 'w', encoding='ascii', newline='\n') as f:
        f.write(content)
         
def process_hdf5_file(args):
    """Worker function executed inside the multiprocessing pool"""
    i, list_metallicity, init_folder_path, dir_workspace, path_av_data, dir_alpha_table, stellar_data, true_name = args
    num_ss = int(i[12:15])    
    T = stellar_data['Teff']
    logg = stellar_data['logg']
    if T==0: #there is some gaps in the data ?
        T = float(i[1:3])*100
        logg = float(i[4:6])/10
    # Determine local environment index classifications
    if i[6] == 'p':
        metallicity = list_metallicity['0.5']
        index = 0.5
    else:
        grid_key = i[7:9]
        if grid_key == '00': 
            metallicity = list_metallicity['0']
            index = 0
        elif grid_key == '05': 
            metallicity = list_metallicity['-0.5']
            index = -0.5
        elif grid_key == '10': 
            metallicity = list_metallicity['-1']
            index = -1
        elif grid_key == '20': 
            metallicity = list_metallicity['-2']
            index = -2
        elif grid_key == '30': 
            metallicity = list_metallicity['-3']
            index = -3
        elif grid_key == '40': 
            metallicity = list_metallicity['-4']
            index = -4
        else:
            return # Skip if match structure is unidentifiable
    path_av_file = os.path.join(path_av_data, true_name)
        
    # Initialize workspace files 
    init_task(
        T=T, logg=logg, metallicity=metallicity, index=index, num_ss=num_ss,
        init_folder_path=init_folder_path, dir_workspace=dir_workspace,
        path_av_file=path_av_file, i=i, dir_alpha_table=dir_alpha_table
    )
    
    folder = os.path.join(dir_workspace, i[0:-9])
    
    # Ensure compiling target exists before running subshells
    if not os.path.exists(os.path.join(folder, 'mk')):
        print(f"Error: Work folder or compilation scripts missing in {folder}")
        return

    print(f"All parameters set for {i[0:-9]}. Launching MESA compilation at {folder}...")
    
    # Establish environment dictionary tracking the cluster SDK setups
    custom_env = os.environ.copy()
    custom_env['MESASDK_ROOT'] = '/g/data/y89/rm1634/mesasdk_old'
    
    # Sequence evaluation together using an explicit location pointer (cwd)
    # The commands share execution tracking using standard sequential shell execution chains (&&)
    cmd_chain = "./clean && ./mk && qsub qsub.mesa_init"
    
    try:
        subprocess.run(cmd_chain, shell=True, cwd=folder, env=custom_env, check=True)
    except subprocess.CalledProcessError as e:
        print(f"Failure encountered during compilation/submission phase for {i[0:-9]}: {e}")


if __name__ == '__main__':    
    init_folder_path = "/g/data/y89/rm1634/code_folder_test/mesa-r10000/star/test_suite/star_calibration_init_"
    dir_workspace = "/g/data/y89/rm1634/code_folder_test/mesa-r10000/star/test_suite"
    csv_path = "/g/data/y89/rm1634/code_folder_test/useful_code_not_to_be_pushed/Stagger_XYZ.csv"
    path_av_data = '/g/data1a/y89/yz1465/stagger/stagger-grid/mean'
    path_stellar_data_stagger = '/g/data/y89/rm1634/code_folder_test/useful_code_not_to_be_pushed/stagger_grid_data/grid_overview_regular.txt'
    alpha_table = '/g/data/y89/rm1634/code_folder_test/useful_code_not_to_be_pushed/stagger_grid_data/alpha_param.dat'
    # Parse data assets
    stellar_data, list_stagger_id = parse_stellar_data(path_stellar_data_stagger)
    list_metallicity = init_metallicity_value(csv_path)
    
    # Collect all matching HDF5 files
    hdf5_files = [
        i for i in os.listdir(path_av_data) 
        if i.endswith('hav.hdf5') and len(i) == 24 and i[:9] in list_stagger_id
    ]

    # Prepare argument structures mapping to our target collection
    args_list = [
        (i, list_metallicity, init_folder_path, dir_workspace, path_av_data, alpha_table, stellar_data[i[:9]],i) 
        for i in hdf5_files
    ]
    
    for i in os.listdir(path_av_data):
        if i.endswith('hav.hdf5') and len(i) == 26 and i[:11] in list_stagger_id:
            reformated_name = i[:3]+i[5:]
            print(reformated_name)
            args_list.append(
        (reformated_name, list_metallicity, init_folder_path, dir_workspace, path_av_data, alpha_table, stellar_data[i[:11]],i) 
    ) 
            
    print(f"Total processing count assigned to run list: {len(hdf5_files)}")
    
    # FIXED: Spawns an active multiprocessing processing pool utilizing the hardware's available core count
    num_workers = min(multiprocessing.cpu_count(), len(args_list))
    if num_workers > 0:
        print(f"Starting execution pool across {num_workers} parallel workers.")
        with multiprocessing.Pool(processes=num_workers) as pool:
            pool.map(process_hdf5_file, args_list)
    else:
        print("No matching datasets found to process.")