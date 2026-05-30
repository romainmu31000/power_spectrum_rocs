import os 
import numpy as np
import multiprocessing
import write_dat_1_vector_Lv0
import get_separation
import get_av_value_Lv3
import read_dat_1_vector
import pyfftw
import scipy.fftpack as sfft
import read_meshfile_Lv2
import f90nml
class vec(object):
    def __init__(self):
        self.x = 0
        self.y = 0
        self.z = 0

def multiprocess_read_1_vector(idx,grid_name,vmod,dat_path,noghost,y):
    # vector_test = read_dat_1_vector.read_dat(grid_name,vmod,dat_path,noghost)
    vector = read_dat_1_vector.read_dat(grid_name,vmod,dat_path,noghost)
    return idx, [vector.x[:,y,:],vector.y[:,y,:],vector.z[:,y,:]]

def get_k_magnitude(freq_kx, freq_kz):

    kx_grid, kz_grid = np.meshgrid(freq_kx, freq_kz, indexing='ij')
    k = np.sqrt(kx_grid**2 + kz_grid**2)
    return k, kx_grid, kz_grid

def power_spectrum(number):

    number =  number =  number*np.conjugate(number)
    
    return number
# Ghost layers are excluded by default.
# Input: 1. grid_name: name of the model. E.g., 'sun'
# 2. vmod: simulation version. E.g., '02' or '05'
# 3. dat_path : full path to the file containing the .dat with ui saved
# 4. noghost: data-cube contains ghost layer or not? (5 layers on top and bottom)
# 5. save : save in the directory file the fft
def get_turbulent_spectrum_snapshot_kx_kz(idx,grid_name: str,vmod :str,dat_path :str,noghost = True,save = False,y=70):
    class vec(object):
        def __init__(self):
            self.x = 0
            self.y = 0
            self.z = 0
            
    ui = read_dat_1_vector.read_dat(grid_name,vmod,dat_path,noghost)
    ui.x = ui.x.astype(complex)
    ui.y = ui.y.astype(complex)
    ui.z = ui.z.astype(complex)

    #realise the 2D spatial fft so ui(x,y,z) -> ui(kx,y,kz)
    separation = get_separation.get_separation()
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=dat_path[:-21]+separation+grid_name+vmod+'.msh')
    lenght_datacube['xdn'] = lenght_datacube['xdn'] * 10**8 #convertion from Mm to cm 
    lenght_datacube['ydn'] = lenght_datacube['ydn'] * 10**8 #convertion from Mm to cm 
    lenght_datacube['zdn'] = lenght_datacube['zdn'] * 10**8 #convertion from Mm to cm 
    factor = lenght_datacube['xdn']*lenght_datacube['zdn']/(len(lenght_datacube['xdn'])*len(lenght_datacube['zdn']))
    ui.x[:,y,:] = factor*pyfftw.builders.fft2(ui.x[:,y,:] ,norm="ortho")()
    ui.y[:,y,:] = factor*pyfftw.builders.fft2(ui.y[:,y,:] ,norm="ortho")()
    ui.z[:,y,:] = factor*pyfftw.builders.fft2(ui.z[:,y,:] ,norm="ortho")()
    
    # put back the frequency in croissant order
    ui.x[:,y,:] = sfft.fftshift(ui.x[:,y,:])
    ui.y[:,y,:] = sfft.fftshift(ui.y[:,y,:])
    ui.z[:,y,:] = sfft.fftshift(ui.z[:,y,:])
    #save the power spectrum of ui
    if save:
        ui_fft = vec()
        ui_fft.x = power_spectrum(ui.x)
        ui_fft.y = power_spectrum(ui.y)
        ui_fft.z = power_spectrum(ui.z)
        dat_path = dat_path[:-4]+'_fft.dat'
        write_dat_1_vector_Lv0.write_dat(dat_path,ui_fft)
    # return the index together with the data so caller can place it correctly
    return idx, [ui.x[:,y,:], ui.y[:,y,:], ui.z[:,y,:]]


#return the spatial fft of each _ui.dat in the file so we got ui(t,kx,y,kz)
def get_turbulent_spectrum_t_kx_kz(grid_name: str,vmod :str,directory_path :str,noghost = True,save = False,for_plot = False,y=70):
    dir_list = sorted(os.listdir(directory_path))
    separation = get_separation.get_separation()
    nb_dat_in_file = 0
    for ii in dir_list:
        #look for the .dat to know in which file there is actual data 
        if ii.endswith("_ui.dat"):
            nb_dat_in_file += 1
    nx,ny,nz = get_av_value_Lv3.get_nx_ny_nz(grid_name,vmod,noghost)
            
    remap_files = [ii for ii in dir_list if ii.endswith("_ui.dat")]
    nb_dat_in_file = len(remap_files)
    
    # Initialize output array
    list_snapshot = np.zeros((nb_dat_in_file, 3, nx, nz),dtype=np.complex128)
    
    # Prepare arguments for multiprocessing
    tasks = []
    for idx, ii in enumerate(remap_files):
        dat_path = directory_path + separation + ii
        tasks.append((idx, grid_name,vmod,dat_path,noghost,save,y))
    
    # Multiprocess reading
    max_processes = multiprocessing.cpu_count()
    with multiprocessing.Pool(processes=max_processes) as pool:
        results = pool.starmap(get_turbulent_spectrum_snapshot_kx_kz, tasks)

    # Populate array from results
    for idx, density in results:
        list_snapshot[idx, :] = density

    list_t = 30*np.arange(nb_dat_in_file)  # s
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=dat_path[:-21]+separation+grid_name+vmod+'.msh')
    freq_kx = np.fft.fftfreq(nx,abs(lenght_datacube['xdn'][0]-lenght_datacube['xdn'][1]))  # Mm^-1
    freq_kz = np.fft.fftfreq(nz,abs(lenght_datacube['zdn'][0]-lenght_datacube['zdn'][1]))  # Mm^-1
    freq_kx = np.fft.fftshift(freq_kx)
    freq_kz = np.fft.fftshift(freq_kz)
    if for_plot:
        list_snapshot = power_spectrum(list_snapshot)
    return list_snapshot, list_t, freq_kx, freq_kz

#to sort how to make fft on t,x,z
def get_turbulent_spectrum_omega_kx_kz(grid_name: str,vmod :str,directory_path :str,noghost = True,save = True,y = 70 ,for_plot = False):
    dir_list = sorted(os.listdir(directory_path))
    separation = get_separation.get_separation()
    time_step = f90nml.read(directory_path+separation+"input"+vmod+".txt")['IO']['tsnap'] * 100 #s
    nb_dat_in_file = 0
    for ii in dir_list:
        #look for the .dat to know in which file there is actual data 
        if ii.endswith("_ui.dat"):
            nb_dat_in_file += 1
    nx,ny,nz = get_av_value_Lv3.get_nx_ny_nz(grid_name,vmod,noghost)
            
    remap_files = [ii for ii in dir_list if ii.endswith("_ui.dat")]
    nb_dat_in_file = len(remap_files)
    
    # Initialize output array
    list_snapshot = np.zeros((nb_dat_in_file, 3, nx, nz),dtype=np.complex128)
    
    # Prepare arguments for multiprocessing
    tasks = []
    for idx, ii in enumerate(remap_files):
        dat_path = directory_path + separation + ii
        tasks.append((idx, grid_name,vmod,dat_path,noghost,save,y))
    
    # Multiprocess reading
    max_processes = multiprocessing.cpu_count()
    with multiprocessing.Pool(processes=max_processes) as pool:
        results = pool.starmap(get_turbulent_spectrum_snapshot_kx_kz, tasks)
    print("start the reorder")
    # Populate array from results
    for idx, density in results:
        list_snapshot[idx, :] = density
    # fft on time
    print("starting the temporal fft")
    list_snapshot[:,:,:,:] = time_step*pyfftw.builders.fft(list_snapshot[:,:,:,:],axis=0 ,norm="ortho")()
    list_snapshot[:,:,:,:] = sfft.fftshift(list_snapshot[:,:,:,:],axes = 0)
    print("time fft finished")
    freq_f = np.fft.fftfreq(nb_dat_in_file,d=time_step)#hz
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=dat_path[:-21]+separation+grid_name+vmod+'.msh')
    freq_kx = np.fft.fftfreq(nx,abs(lenght_datacube['xdn'][0]-lenght_datacube['xdn'][1]))  # Mm^-1
    freq_kz = np.fft.fftfreq(nz,abs(lenght_datacube['zdn'][0]-lenght_datacube['zdn'][1]))  # Mm^-1
    freq_kx = np.fft.fftshift(freq_kx)
    freq_kz = np.fft.fftshift(freq_kz)
    freq_f = np.fft.fftshift(freq_f)
    if for_plot:
        list_snapshot = power_spectrum(list_snapshot)
    return list_snapshot[:,:,:,:],freq_f,freq_kx,freq_kz

def get_turbulent_spectrum_omega_x_z(grid_name: str,vmod :str,directory_path :str,noghost = True,save = True,y = 70,for_plot = False):
    dir_list = sorted(os.listdir(directory_path))
    separation = get_separation.get_separation()
    nb_dat_in_file = 0
    nx,ny,nz = get_av_value_Lv3.get_nx_ny_nz(grid_name,vmod,noghost)
    separation = get_separation.get_separation()
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=directory_path+separation+grid_name+vmod+'.msh')
    x = lenght_datacube['xdn']*10**8# cm
    z = lenght_datacube['zdn']*10**8# cm
    remap_files = [ii for ii in dir_list if ii.endswith("_ui.dat")]
    nb_dat_in_file = len(remap_files)
    
    # Initialize output array
    list_snapshot = np.zeros((nb_dat_in_file, 3, nx, nz),dtype=np.complex128)
    
    # Prepare arguments for multiprocessing
    tasks = []
    for idx, ii in enumerate(remap_files):
        dat_path = directory_path + separation + ii
        tasks.append((idx, grid_name,vmod,dat_path,noghost,y))
    
    # Multiprocess reading
    with multiprocessing.Pool(processes=100) as pool:
        results = pool.starmap(multiprocess_read_1_vector, tasks)

    # Populate array from results
    for idx, density in results:
        list_snapshot[idx, :] = density

    # fft on the time dimension (t,i,kx,y,kz -> fft over t)
    # t is axis 0; we perform the transform for **all components i**.
    # vectorised call removes expensive slicing and multiprocessing overhead.
    # list_snapshot has shape (t, i, kx, y, kz) and the fft is applied along
    # axis 0 simultaneously for every i.
    time_step = f90nml.read(directory_path+separation+"input"+vmod+".txt")['IO']['tsnap'] * 100 #s
    list_snapshot[:,:,:,:] = time_step*pyfftw.builders.fft(list_snapshot[:,:,:,:], axis=0 ,norm="ortho")()
    list_snapshot[:,:,:,:] = sfft.fftshift(list_snapshot[:,:,:,:],axes = 0)
    freq_f = np.fft.fftfreq(nb_dat_in_file, d=time_step)  # hz
    freq_f = np.fft.fftshift(freq_f)
    print("finished the fft")
    if for_plot:
        list_snapshot[:,:,:,:] = power_spectrum(list_snapshot[:,:,:,:])
        print("finish to transform into power spectrum")
    return list_snapshot[:,:,:,:], freq_f, x, z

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
    r0 = 1.0
    r1 = r0 + r_bin

    lst_r_axis= list()
    lst_power = list()
    while (r0<=image.shape[0]//2):
        # Points in radius r0 < r <= r1
        lgc_in_bin = np.logical_and(r>r0, r<=r1)
        lst_r_axis.append( 0.5 * (r0 + r1) )
        # Sum of all pixels in this radius range
        lst_power.append(image[lgc_in_bin].sum())# / len(image[lgc_in_bin]) )

        r0 = r1
        r1 = r0 + r_bin
    #end while
    
    return np.stack(np.array(lst_r_axis, np.array(lst_power)), axis=1)


#function that return datacube of ui(t/omega,k,tau) with the list of freq_t = frequency/time of the correspond snapshot and the diferent k available 
def get_turbulent_spectrum_k_tau_new(grid_name: str,vmod :str,directory_path :str,omega: bool,y: int,noghost = True,save = False,for_plot = False):
    # choose if you want k_f or k_t
    separation = get_separation.get_separation()
    lenght_datacube = read_meshfile_Lv2.read_meshfile(grid_name,vmod, noghost=True, choice='detailed',msh_path=directory_path[:-21]+separation+grid_name+vmod+'.msh')
    if omega :list_snapshot,freq_t,freq_kx,freq_kz = get_turbulent_spectrum_omega_kx_kz(grid_name,vmod,directory_path,noghost,save,70)
    else:list_snapshot,freq_t,freq_kx,freq_kz = get_turbulent_spectrum_t_kx_kz(grid_name,vmod,directory_path,noghost,save)
    shape_snapshot = list_snapshot.shape
    len_k = np.shape(azimuthal_new(list_snapshot[0,1,:,:]))[0]
    list_snapshot_k = np.zeros((shape_snapshot[0],3,len_k,2), dtype=np.complex128)
    list_snapshot = power_spectrum(list_snapshot)
    for jj in range(shape_snapshot[0]):
        for kk in range(3):
            list_snapshot_k[jj,kk,:] = azimuthal_new(list_snapshot[jj,kk,:,:])
    return list_snapshot_k , azimuthal_new(list_snapshot_k[0,0,:,:])[:,0]/(abs(lenght_datacube[0]-lenght_datacube[-1])/2)
