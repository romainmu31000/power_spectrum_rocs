import os 
import numpy as np
import multiprocessing
import write_dat_1_vector_Lv0
import get_separation
import get_av_value_Lv3
import read_dat_Lv3
import pyfftw
import scipy.fftpack as sfft
import get_av_value_Lv3
from multiprocessing import shared_memory
import read_meshfile_Lv2
import f90nml
import read_dat_1_scalar_Lv3
import get_separation
class vec(object):
    def __init__(self):
        self.x = 0
        self.y = 0
        self.z = 0

# --- Optimized Worker ---
def _worker_shared_fft(idx, grid_name, vmod, dat_path, noghost, y, shm_name, shape, dtype):
    """
    Worker: Reads a file, performs 2D FFT on slice y, 
    and writes directly to shared memory.
    """
    # 1. Read the data (3D cube)
    density = read_dat_1_scalar_Lv3.read_dat(grid_name, vmod, dat_path, noghost)
    density_slice = density[:, y, :].astype(np.complex128)
    
    # 2. Perform 2D FFT on the slice
    # Note: We use the local slice to save memory
    separation = get_separation.get_separation()
    mesh_path = dat_path
    while mesh_path[-1] != '/' or mesh_path == dat_path:
        mesh_path = mesh_path[:-1]
    mesh_path = os.path.join(mesh_path,grid_name+vmod+'.msh')
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=mesh_path)
    lenght_datacube['xdn'] = lenght_datacube['xdn'] * 10**8 #convertion from Mm to cm 
    lenght_datacube['zdn'] = lenght_datacube['zdn'] * 10**8 #convertion from Mm to cm 
    fft_slice = lenght_datacube['xdn']*lenght_datacube['zdn']/(len(lenght_datacube['xdn'])*len(lenght_datacube['zdn'])) * pyfftw.builders.fft2(density_slice, norm="forward")()
    fft_slice = sfft.fftshift(fft_slice)
    
    # 3. Access Shared Memory
    existing_shm = shared_memory.SharedMemory(name=shm_name)
    # Create a numpy array view of the shared buffer
    shared_array = np.ndarray(shape, dtype=dtype, buffer=existing_shm.buf)
    
    # 4. Write directly to the correct temporal index
    shared_array[idx, :, :] = fft_slice
    
    # 5. Clean up local reference
    existing_shm.close()
    existing_shm.unlink()
    return idx
# --- Optimized Worker ---
def _worker_shared_fft_3D_density(idx, grid_name, vmod, dat_path, noghost, shm_name, shape, dtype):
    """
    Worker: Reads a file, performs 2D FFT on slice y, 
    and writes directly to shared memory.
    """
    # 1. Read the data (3D cube)
    density_slice = read_dat_Lv3.read_dat(grid_name, vmod, dat_path, 'density', noghost).astype(np.complex128)
    
    # 2. Perform 2D FFT on the slice
    # Note: We use the local slice to save memory
    separation = get_separation.get_separation()
    directory_path = dat_path
    while directory_path[-1]!=separation:
        directory_path = directory_path[:-1]
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=directory_path+separation+grid_name+vmod+'.msh')
    lenght_datacube['xdn'] = lenght_datacube['xdn'] * 10**8 #convertion from Mm to cm 
    lenght_datacube['zdn'] = lenght_datacube['zdn'] * 10**8 #convertion from Mm to cm 
    fft_slice = lenght_datacube['xdn']*lenght_datacube['zdn']/(len(lenght_datacube['xdn'])*len(lenght_datacube['zdn'])) * pyfftw.builders.fft2(density_slice, axes=(0,2), norm="forward")()
    fft_slice = sfft.fftshift(fft_slice,axes=(0,2))
    
    # 3. Access Shared Memory
    existing_shm = shared_memory.SharedMemory(name=shm_name)
    # Create a numpy array view of the shared buffer
    shared_array = np.ndarray(shape, dtype=dtype, buffer=existing_shm.buf)
    
    # 4. Write directly to the correct temporal index
    shared_array[idx, :, :, :] = fft_slice
    
    # 5. Clean up local reference
    existing_shm.close()
    return idx

# --- Optimized Worker ---
def _worker_shared_fft_3D(idx, grid_name, vmod, dat_path, noghost, shm_name, shape, dtype):
    """
    Worker: Reads a file, performs 2D FFT on slice y, 
    and writes directly to shared memory.
    """
    # 1. Read the data (3D cube)
    density_slice = read_dat_1_scalar_Lv3.read_dat(grid_name, vmod, dat_path, 'density', noghost).astype(np.complex128)
    
    # 2. Perform 2D FFT on the slice
    # Note: We use the local slice to save memory
    separation = get_separation.get_separation()
    directory_path = dat_path
    while directory_path[-1]!=separation:
        directory_path = directory_path[:-1]
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=directory_path+separation+grid_name+vmod+'.msh')
    lenght_datacube['xdn'] = lenght_datacube['xdn'] * 10**8 #convertion from Mm to cm 
    lenght_datacube['zdn'] = lenght_datacube['zdn'] * 10**8 #convertion from Mm to cm 
    factor = abs(max(lenght_datacube['xdn'])-min(lenght_datacube['xdn']))*abs(max(lenght_datacube['zdn'])-min(lenght_datacube['zdn']))/(len(lenght_datacube['xdn'])*len(lenght_datacube['zdn']))
    fft_slice = factor *  pyfftw.interfaces.numpy_fft.fft2(density_slice, axes=(0,2), norm="forward")
    # TEST A PTETRE CHANGER pyfftw.builders.fft2(density_slice, axes=(0,2), norm="forward")()
    fft_slice = sfft.fftshift(fft_slice,axes=(0,2))
    
    # 3. Access Shared Memory
    existing_shm = shared_memory.SharedMemory(name=shm_name)
    # Create a numpy array view of the shared buffer
    shared_array = np.ndarray(shape, dtype=dtype, buffer=existing_shm.buf)
    
    # 4. Write directly to the correct temporal index
    shared_array[idx, :, :, :] = fft_slice
    
    # 5. Clean up local reference
    existing_shm.close()
    return idx

def multiprocess_read(idx,grid_name,vmod,dat_path,noghost,y):
    # vector_test = read_dat_1_vector.read_dat(grid_name,vmod,dat_path,noghost)
    density = read_dat_Lv3.read_dat(grid_name,vmod,dat_path,'density',noghost)
    return idx, density

def multiprocess_read_speed(idx,grid_name,vmod,dat_path,noghost):
    # vector_test = read_dat_1_vector.read_dat(grid_name,vmod,dat_path,noghost)
    density = read_dat_1_scalar_Lv3.read_dat(grid_name,vmod,dat_path,'',noghost)
    return idx, density

def power_spectrum(number):
    number =  number*np.conjugate(number)
    
    return number
# Ghost layers are excluded by default.
# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. dat_path : full path to the file containing the .dat with ui saved
# 4. noghost: data-cube contains ghost layer or not? (5 layers on top and bottom)
# 5. save : save in the directory file the fft
def get_turbulent_spectrum_snapshot_kx_kz(idx,grid_name: str,vmod :str,dat_path :str,noghost = True,save = False,y=70):

    density = read_dat_Lv3.read_dat(grid_name,vmod,dat_path,'density',noghost)
    density = density.astype(complex)
    #realise the 2D spatial fft so ui(x,y,z) -> ui(kx,y,kz)
    separation = get_separation.get_separation()
    mesh_path = dat_path
    while mesh_path[-1] != '/' or mesh_path == dat_path:
        mesh_path = mesh_path[:-1]
    mesh_path = os.path.join(mesh_path,grid_name+vmod+'.msh')
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=mesh_path)
    lenght_datacube['xdn'] = lenght_datacube['xdn'] * 10**8 #convertion from Mm to cm 
    lenght_datacube['zdn'] = lenght_datacube['zdn'] * 10**8 #convertion from Mm to cm 
    density[:,y,:] = lenght_datacube['xdn']*lenght_datacube['zdn']/(len(lenght_datacube['xdn'])*len(lenght_datacube['zdn'])) * pyfftw.builders.fft2(density[:,y,:],norm="forward")()
    # put back the frequency in croissant order
    density[:,y,:] = sfft.fftshift(density[:,y,:],axes=(0,1))
    #save the power spectrum of ui
    if save:
        density = power_spectrum(density)
        dat_path = dat_path[:-4]+'_fft.dat'
        write_dat_1_vector_Lv0.write_dat(dat_path,density)
    # return the index together with the data so caller can place it correctly
    return idx, density


#return the spatial fft of each _ui.dat in the file so we got ui(t,kx,y,kz)
def get_turbulent_spectrum_t_kx_kz(grid_name: str,vmod :str,directory_path :str,noghost = True,save = False,for_plot = False,y=70):
    
    dir_list = sorted(os.listdir(directory_path))
    separation = get_separation.get_separation()
    nb_dat_in_file = 0
    for ii in dir_list:
        #look for the .dat to know in which file there is actual data 
        if ii.endswith("remap.dat"):
            nb_dat_in_file += 1
    nx,ny,nz = get_av_value_Lv3.get_nx_ny_nz(grid_name,vmod,directory_path,noghost)
            
    remap_files = [ii for ii in dir_list if ii.endswith("remap.dat")]
    nb_dat_in_file = len(remap_files)
    
    # Initialize output array
    list_snapshot = np.zeros((nb_dat_in_file, nx, nz),dtype=np.complex128)
    
    # Prepare arguments for multiprocessing
    tasks = []
    for idx, ii in enumerate(remap_files):
        dat_path = directory_path + separation + ii
        tasks.append((idx, grid_name,vmod,dat_path,noghost,save,y))
    
    # Multiprocess reading
    max_processes = min(multiprocessing.cpu_count(),300)
    with multiprocessing.Pool(processes=max_processes) as pool:
        results = pool.starmap(get_turbulent_spectrum_snapshot_kx_kz, tasks)
    # Populate array from results
    for idx, density in results:
        list_snapshot[idx, :] = density[:,y,:]
    separation = get_separation.get_separation()
    time_step = f90nml.read(directory_path+separation+"input"+vmod+".txt")['IO']['tsnap'] * 100 #s
    list_t = time_step*np.arange(nb_dat_in_file)  # s
    separation = get_separation.get_separation()
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=directory_path+separation+grid_name+vmod+'.msh')
    freq_kx = np.fft.fftfreq(len(lenght_datacube['xdn']),abs(lenght_datacube['xdn'][0]-lenght_datacube['xdn'][1])*1000)  # km^-1
    freq_kz = np.fft.fftfreq(len(lenght_datacube['zdn']),abs(lenght_datacube['zdn'][0]-lenght_datacube['zdn'][1])*1000)  # km^-1
    freq_kx = np.fft.fftshift(freq_kx)
    freq_kz = np.fft.fftshift(freq_kz)
    if for_plot:
        list_snapshot = power_spectrum(list_snapshot)
    return list_snapshot, list_t, freq_kx, freq_kz

#to sort how to make fft on t,x,z
# --- Optimized Main Function ---
def get_turbulent_spectrum_omega_kx_kz(grid_name: str, vmod: str, directory_path: str, noghost=True, save=True, y=70, for_plot=False):
    dir_list = sorted(os.listdir(directory_path))
    separation = get_separation.get_separation()
    remap_files = [ii for ii in dir_list if ii.endswith("remap.dat")]
    nb_dat_in_file = len(remap_files)
    
    nx, ny, nz = get_av_value_Lv3.get_nx_ny_nz(grid_name, vmod, directory_path, noghost)
    
    # 1. Define Array Properties
    shape = (nb_dat_in_file, nx, nz)
    dtype = np.complex128
    
    # 2. Create Shared Memory Block
    # Calculate bytes: (Time * X * Z) * 16 bytes per complex128
    nbytes = np.prod(shape) * np.dtype(dtype).itemsize
    shm = shared_memory.SharedMemory(create=True, size=nbytes)
    
    try:
        # Create a numpy array that uses the shared memory buffer
        list_snapshot = np.ndarray(shape, dtype=dtype, buffer=shm.buf)
        list_snapshot[:] = 0 # Initialize with zeros
        
        # 3. Prepare Tasks
        tasks = []
        for idx, ii in enumerate(remap_files):
            dat_path = os.path.join(directory_path, ii)
            tasks.append((idx, grid_name, vmod, dat_path, noghost, y, shm.name, shape, dtype))
        
        # 4. Run Multiprocessing
        max_processes = min(multiprocessing.cpu_count(),300)
        print(f"Starting parallel 2D FFTs on {max_processes} cores...")
        with multiprocessing.Pool(processes=max_processes) as pool:
            # We use imap_unordered to track progress without waiting for a full list
            for i, _ in enumerate(pool.starmap(_worker_shared_fft, tasks)):
                if i % 100 == 0: print(f"Processed {i}/{nb_dat_in_file} snapshots")

        # 5. Temporal FFT (1D)
        # At this point, list_snapshot is already populated!
        print("Starting the temporal FFT...")
        # PyFFTW is significantly faster for large arrays
        separation = get_separation.get_separation()
        time_step = f90nml.read(directory_path+separation+"input"+vmod+".txt")['IO']['tsnap'] * 100 #s
        list_snapshot[:, :, :] = time_step * pyfftw.builders.fft(list_snapshot, axis=0, norm="forward")()
        list_snapshot[:, :, :] = sfft.fftshift(list_snapshot, axes=0)
        print("Temporal FFT finished.")

        # 6. Generate frequency axis
        freq_f = np.fft.fftshift(np.fft.fftfreq(nb_dat_in_file, d=time_step))
        separation = get_separation.get_separation()
        lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=directory_path+grid_name+vmod+'.msh')
        freq_kx = np.fft.fftfreq(len(lenght_datacube['xdn']),abs(lenght_datacube['xdn'][0]-lenght_datacube['xdn'][1])*1000)  # km^-1
        freq_kz = np.fft.fftfreq(len(lenght_datacube['zdn']),abs(lenght_datacube['zdn'][0]-lenght_datacube['zdn'][1])*1000)  # km^-1
        # Create a final copy to return so we can safely unlink shared memory
        result_array = list_snapshot.copy()
        
    finally:
        # 7. CRITICAL: Clean up shared memory to avoid RAM leaks
        shm.close()
        shm.unlink()

    return result_array, freq_f, freq_kx, freq_kz

#to sort how to make fft on t,x,z
# --- Optimized Main Function ---
def get_turbulent_spectrum_omega_kx_kz_3D(grid_name: str, vmod: str, directory_path: str, end_file_name: str ,noghost=True,):
    
    dir_list = sorted(os.listdir(directory_path))
    remap_files = [ii for ii in dir_list if (ii.endswith(end_file_name) and ii.endswith(".dat"))]
    file = open(os.path.join(directory_path,grid_name+vmod+'_list_file.txt'),'w')
    for i in remap_files:
        file.write("{}\n".format(i))
    file.close()
    nb_dat_in_file = len(remap_files)
    separation = get_separation.get_separation()
    time_step = f90nml.read(directory_path+separation+"input"+vmod+".txt")['IO']['tsnap'] * 100 #s
    nx, ny, nz = get_av_value_Lv3.get_nx_ny_nz(grid_name, vmod,directory_path, noghost)
    # 1. Define Array Properties
    shape = (nb_dat_in_file, nx, ny, nz)
    dtype = np.complex128
    
    # 2. Create Shared Memory Block
    # Calculate bytes: (Time * X * Y * Z) * 16 bytes per complex128
    nbytes = nb_dat_in_file * nx * ny * nz * np.dtype(dtype).itemsize
    shm = shared_memory.SharedMemory(create=True, size=nbytes)

    # Create a numpy array that uses the shared memory buffer
    list_snapshot = np.ndarray(shape, dtype=dtype, buffer=shm.buf)
    list_snapshot[:] = 0 # Initialize with zeros
    
    # 3. Prepare Tasks
    tasks = []
    for idx, ii in enumerate(remap_files):
        dat_path = os.path.join(directory_path, ii)
        tasks.append((idx, grid_name, vmod, dat_path, noghost, shm.name, shape, dtype))
    
    # 4. Run Multiprocessing
    max_processes = min(multiprocessing.cpu_count(),300)
    print(f"Starting parallel 2D FFTs on {max_processes} cores...")
    with multiprocessing.Pool(processes=max_processes) as pool:
        # We use imap_unordered to track progress without waiting for a full list
        for i, _ in enumerate(pool.starmap(_worker_shared_fft_3D, tasks)):
            if i % 10 == 0: print(f"Processed {i}/{nb_dat_in_file} snapshots")

    # 5. Temporal FFT (1D)
    # At this point, list_snapshot is already populated!
    print("Starting the temporal FFT...")
    # PyFFTW is significantly faster for large arrays
    list_snapshot[:, :, :, :] = time_step * pyfftw.builders.fft(list_snapshot, axis=0, norm="forward")()
    list_snapshot[:, :, :, :] = sfft.fftshift(list_snapshot, axes=0)
    print("Temporal FFT finished.")

    # 6. Generate frequency axis
    freq_f = np.fft.fftshift(np.fft.fftfreq(nb_dat_in_file, d=time_step))
    separation = get_separation.get_separation()
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=directory_path+separation+grid_name+vmod+'.msh')
    freq_kx = np.fft.fftfreq(len(lenght_datacube['xdn']),abs(lenght_datacube['xdn'][0]-lenght_datacube['xdn'][1])*1000)  # km^-1
    freq_kz = np.fft.fftfreq(len(lenght_datacube['zdn']),abs(lenght_datacube['zdn'][0]-lenght_datacube['zdn'][1])*1000)  # km^-1
    final_data = list_snapshot.copy()
    pyfftw.interfaces.cache.disable()
    pyfftw.interfaces.cache.enable()
    # 8. Safely clean up shared memory to avoid leaks and warnings
    shm.close()
    shm.unlink()
    
    # Return the COPY, not the shared memory view
    return final_data, freq_f, freq_kx, freq_kz

def get_turbulent_spectrum_omega_x_z_speed(grid_name: str,vmod :str,directory_path :str,noghost = True,save = True,for_plot = False, end_with = ''):
    dir_list = sorted(os.listdir(directory_path))
    separation = get_separation.get_separation()
    nb_dat_in_file = 0
    nx,ny,nz = get_av_value_Lv3.get_nx_ny_nz(grid_name,vmod,directory_path,noghost)
    separation = get_separation.get_separation()
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=directory_path+separation+grid_name+vmod+'.msh')
    x = lenght_datacube['xdn']*10**8# cm
    z = lenght_datacube['zdn']*10**8# cm
    remap_files = [ii for ii in dir_list if (ii.endswith("remap.dat") or ii.endswith(end_with))]
    nb_dat_in_file = len(remap_files)
    # Initialize output array
    list_snapshot = np.zeros((nb_dat_in_file, nx, ny, nz),dtype=np.complex128)
    
    # Prepare arguments for multiprocessing
    tasks = []
    for idx, ii in enumerate(remap_files):
        dat_path = directory_path + separation + ii
        tasks.append((idx, grid_name,vmod,dat_path,noghost))
    
    # Multiprocess reading
    with multiprocessing.Pool(processes=128) as pool:
        results = pool.starmap(multiprocess_read_speed, tasks)
    # Populate array from results
    for idx, density in results:
        list_snapshot[idx, :] = density[:,:,:]

    # fft on the time dimension (t,i,kx,y,kz -> fft over t)
    # t is axis 0; we perform the transform for **all components i**.
    # vectorised call removes expensive slicing and multiprocessing overhead.
    # list_snapshot has shape (t, i, kx, y, kz) and the fft is applied along
    # axis 0 simultaneously for every i.
    separation = get_separation.get_separation()
    time_step = f90nml.read(directory_path+separation+"input"+vmod+".txt")['IO']['tsnap'] * 100 #s
    print("starting temporal fft")
    list_snapshot = time_step*pyfftw.builders.fft(list_snapshot, axis=0, norm="forward")()
    list_snapshot = np.fft.fftshift(list_snapshot, axes=0)    
    
    # list_snapshot[:,:,:] = time_step*pyfftw.builders.fft(list_snapshot[:,:,:], axis=0,norm="forward")()
    # list_snapshot[:,:,:] = sfft.fftshift(list_snapshot[:,:,:],axes = 0)
    freq_f = np.fft.fftfreq(nb_dat_in_file, d=time_step)  # hz
    freq_f = np.fft.fftshift(freq_f)
    
    print("finished the fft")
    if for_plot:
        list_snapshot = power_spectrum(list_snapshot)
    return list_snapshot, freq_f, x, z

def get_turbulent_spectrum_omega_x_z(grid_name: str,vmod :str,directory_path :str,noghost = True,save = True,y = 70,for_plot = False, end_with = ''):
    dir_list = sorted(os.listdir(directory_path))
    separation = get_separation.get_separation()
    nb_dat_in_file = 0
    nx,ny,nz = get_av_value_Lv3.get_nx_ny_nz(grid_name,vmod,directory_path,noghost)
    separation = get_separation.get_separation()
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=directory_path+separation+grid_name+vmod+'.msh')
    x = lenght_datacube['xdn']*1000# km
    z = lenght_datacube['zdn']*1000# km
    remap_files = [ii for ii in dir_list if (ii.endswith("remap.dat") or ii.endswith(end_with))]
    nb_dat_in_file = len(remap_files)
    # Initialize output array
    list_snapshot = np.zeros((nb_dat_in_file, nx, nz),dtype=np.complex128)
    
    # Prepare arguments for multiprocessing
    tasks = []
    for idx, ii in enumerate(remap_files):
        dat_path = directory_path + separation + ii
        if ii.endswith(".dat"):
            tasks.append((idx, grid_name,vmod,dat_path,noghost,y))
    
    # Multiprocess reading
    with multiprocessing.Pool(processes=128) as pool:
        results = pool.starmap(multiprocess_read, tasks)

    # Populate array from results
    for idx, density in results:
        list_snapshot[idx, :] = density[:,y,:]

    # fft on the time dimension (t,i,kx,y,kz -> fft over t)
    # t is axis 0; we perform the transform for **all components i**.
    # vectorised call removes expensive slicing and multiprocessing overhead.
    # list_snapshot has shape (t, i, kx, y, kz) and the fft is applied along
    # axis 0 simultaneously for every i.
    separation = get_separation.get_separation()
    time_step = f90nml.read(directory_path+separation+"input"+vmod+".txt")['IO']['tsnap'] * 100 #s
    list_snapshot[:,:,:] = time_step*pyfftw.builders.fft(list_snapshot[:,:,:], axis=0,norm="forward")()
    list_snapshot[:,:,:] = sfft.fftshift(list_snapshot[:,:,:],axes = 0)
    freq_f = np.fft.fftfreq(nb_dat_in_file, d=time_step)  # hz
    freq_f = np.fft.fftshift(freq_f)
    print("finished the fft")
    if for_plot:
        list_snapshot = power_spectrum(list_snapshot)
    return list_snapshot[:,:,:], freq_f, x, z

import numpy as np

def azimuthal_new_3D(image, center=None, r_bin=1.0):
    """
    Calculate the azimuthally radial profile.

    image - The 3D data (X, Y, Z)
    center - The [x,z] pixel coordinates used as the center. The default is 
             None, which then uses the center of the image.
    r_bin - Width of the radial bins.
    """
    nx, ny, nz = image.shape
    x, z = np.indices((nx, nz))

    if center is None: 
        center = np.array([nx/2.0, nz/2.0])

    r = np.hypot(x - center[0], z - center[1])
    r0 = 0.0
    r1 = r0 + r_bin
    lst_r_axis = []
    lst_power = []
    while r0 <= nx // 2:
        mask_2d = (r > r0) & (r <= r1)
        lst_r_axis.append(0.5 * (r0 + r1))
        idx_x, idx_z = np.where(mask_2d)
        lst_power.append(np.sum(image[idx_x, :, idx_z], axis=0))#/len(idx_x))
        r0 = r1
        r1 = r0 + r_bin
        
    return np.array(lst_r_axis), np.array(lst_power)

def azimuthal_new(image, center=None, r_bin=1.0):
    """
    Calculate the azimuthally radial profile.

    image - The 2D image
    center - The [x,y] pixel coordinates used as the center. The default is 
             None, which then uses the center of the image (including fracitonal pixels).
    ind_upper - Upper limit on index for which the radial profile is computed.
    
    """
    
    # Calculate the indices from the image
    y, x = np.indices(image.shape)

    if (not center): center = np.array([image.shape[1]/2.0, image.shape[0]/2.0])

    # Calculate distance to center.
    r = np.hypot(x - center[0], y - center[1])
    
    # Initially from r0 to r0 + r_bin
    r0 = int(0.0)
    r1 = r0 + r_bin

    lst_r_axis= list()
    lst_power = list()
    while (r0<=image.shape[0]//2):
        # Points in radius r0 < r <= r1
        lgc_in_bin = np.logical_and(r>r0, r<=r1)
        lst_r_axis.append( 0.5 * (r0 + r1) )
        # Sum of all pixels in this radius range
        lst_power.append(image[lgc_in_bin].sum())#/ len(image[lgc_in_bin]))

        r0 = r1
        r1 = r0 + r_bin
    #end while
    return np.stack((np.array(lst_r_axis), np.array(lst_power)), axis=1)


#function that return datacube of ui(t/omega,k,tau) with the list of freq_t = frequency/time of the correspond snapshot and the diferent k available 
def get_turbulent_spectrum_k_tau_new(grid_name: str,vmod :str,directory_path :str,omega: bool,y: int,noghost = True,save = False,for_plot = False):
    # choose if you want k_f or k_t
    if omega :list_snapshot,freq_t,freq_kx,freq_kz = get_turbulent_spectrum_omega_kx_kz(grid_name,vmod,directory_path,noghost,save,70)
    else:list_snapshot,freq_t,freq_kx,freq_kz = get_turbulent_spectrum_t_kx_kz(grid_name,vmod,directory_path,noghost,save,70)
    list_snapshot = power_spectrum(list_snapshot)
    shape_snapshot = list_snapshot.shape
    len_k = np.shape(azimuthal_new(list_snapshot[0,:,:]))[0]
    list_snapshot_k = np.zeros((shape_snapshot[0],len_k,2))
    for jj in range(shape_snapshot[0]):
        list_snapshot_k[jj,:] = azimuthal_new(list_snapshot[jj,:,:])
    return list_snapshot_k,azimuthal_new(list_snapshot_k[0,:,:])[:,0]

#function that return datacube of ui(t/omega,k,tau) with the list of freq_t = frequency/time of the correspond snapshot and the diferent k available 
def get_turbulent_spectrum_k_tau_3D(grid_name: str,vmod :str,directory_path :str,noghost = True,save = False,for_plot = False,end_file_name = '.dat'):
    separation = get_separation.get_separation()
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=directory_path+separation+grid_name+vmod+'.msh')['ydn']
    list_snapshot,freq_t,freq_kx,freq_kz = get_turbulent_spectrum_omega_kx_kz_3D(grid_name,vmod,directory_path,end_file_name)
    shape_snapshot = list_snapshot.shape
    list_snapshot = power_spectrum(list_snapshot)
    list_k,first_slice = azimuthal_new_3D(list_snapshot[0,:,:,:])

    len_k = len(list_k)
    list_snapshot_k = np.zeros((shape_snapshot[0],len_k,shape_snapshot[2]))
    for jj in range(shape_snapshot[0]):
        print("kx kz -> k for the snapshot {}".format(jj))
        list_k,jj_slice = azimuthal_new_3D(list_snapshot[jj,:,:,:])
        list_snapshot_k[jj] = jj_slice
    return list_snapshot_k , list_k/(abs(lenght_datacube[0]-lenght_datacube[-1])/2)

#return a datacube composed of f(y,k) 
def get_turbulent_spectrum_k_y(grid_name: str,vmod :str,dat_path :str):
    kx_kz_datacube = np.zeros((240,230,240), dtype=np.complex128)
    for ii in range(230):
        idx,data = get_turbulent_spectrum_snapshot_kx_kz(ii,grid_name,vmod,dat_path,y=ii)
        kx_kz_datacube[:,ii,:] = data[:,ii,:]
    kx_kz_datacube = power_spectrum(kx_kz_datacube)
    shape_snapshot = np.shape(kx_kz_datacube)
    list_k = azimuthal_new(kx_kz_datacube[:,0,:])[:,0]
    list_snapshot_k = np.zeros((shape_snapshot[1],len(list_k)))
    for jj in range(shape_snapshot[1]):
        list_snapshot_k[jj,:] = azimuthal_new(kx_kz_datacube[:,jj,:])[:,1]
    return list_snapshot_k , list_k

def get_turbulent_spectrum_k_omega_after_av(grid_name: str,vmod :str,directory_path :str,y: int,noghost = True,save = False,for_plot = False):
    density_column = get_av_value_Lv3.get_av_x_z_t(grid_name,vmod,directory_path,'density',noghost)
    density_column = np.mean(density_column,axis=(1,3))
    print("finished to gather the info start the fft")
    separation = get_separation.get_separation()
    time_step = f90nml.read(directory_path+separation+"input"+vmod+".txt")['IO']['tsnap'] * 100 #s 
    density_column = time_step*pyfftw.builders.fft(density_column, axis=0,norm="forward")()
    density_column = sfft.fftshift(density_column,axes = 0)
    freq_f = np.fft.fftfreq(np.shape(density_column)[0], d=time_step)  # hz
    freq_f = np.fft.fftshift(freq_f)
    print("fft done")
    if for_plot:
        density_column = power_spectrum(density_column)
        
    return density_column[:,y],freq_f
    