import matplotlib.pyplot as plt
import get_separation
import read_dat_Lv3
import numpy as np
import get_turbulent_spectrum_density
from matplotlib import animation
import os
import multiprocessing
import write_dat_power_spectrum
import read_meshfile_Lv2
import f90nml
def visual_kx_kz_t(y: int):
    list_snapshot,freq_f,freq_kx,freq_kz=get_turbulent_spectrum_density.get_turbulent_spectrum_t_kx_kz('sun','02',r'/dev/shm/romainmu_save/remap_datacube',True,False,True,y)
    freq_kx *= 1000
    freq_kz *= 1000
    fig = plt.figure()
    ax = plt.axes()
    extent = (min(freq_kz), max(freq_kz), min(freq_kx), max(freq_kx))
    im = ax.imshow(np.real(list_snapshot[100,:,:]),origin='lower', extent=extent, aspect='auto',norm='log')
    fig.colorbar(im, ax=ax)
    ax.set_xlabel('kz(Mm^-1)')
    ax.set_ylabel('kx(Mm^-1)')
    print('start to display')
    ax.set_title(f'power spectrum  for t = 3000s for the layer {y})')
    plt.savefig(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/100th_frame_kx_kz_{}.pdf'.format(y))
    im = ax.imshow(np.real(list_snapshot[1000,:,:]),origin='lower', extent=extent, aspect='auto',norm='log',vmax=10**14,vmin=10**6)
    ax.set_title(f'power spectrum for t = 30000s for the layer {y})')
    plt.savefig(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/1000th_frame_kx_kz_{}.pdf'.format(y))
    print('start to play')
    # anim.save(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/plot_kx_kz_t_{}_density.mp4'.format(y),fps=10,dpi=300)
    print("its overrr")
    
# function to display a specific ui(f,t) with a definite layer
def     visual_k_f(y: int,vmod = '02',directory_path = r'/dev/shm/romainmu_save/remap_datacube', grid_name = 'sun'):
    list_snapshot,freq_k=get_turbulent_spectrum_density.get_turbulent_spectrum_k_tau_3D(grid_name,vmod,directory_path,True,False,True,end_file_name = '.dat')
    separation = get_separation.get_separation()
    time_step = f90nml.read(directory_path+separation+"input"+vmod+".txt")['IO']['tsnap'] * 100 #s
    freq_f = np.fft.fftfreq(len(list_snapshot),time_step)
    freq_f = np.fft.fftshift(freq_f)
    freq_f *= 1000 #hz to mhz
    freq_k *= 1000 #passing from km^-1 to Mm^-1
    print("peparing to save")
    fig = plt.figure()
    ax = plt.axes()
    extent = (min(freq_k), max(freq_k), min(freq_f), max(freq_f))
    print(list_snapshot[:,:,y])
    im = ax.imshow(list_snapshot[:,:,y], origin='lower', aspect='auto', extent=extent, norm='log',Colormap = 'seismic')
    plt.colorbar(im)
    ax.set_xlabel('k(Mm^-1)')
    ax.set_ylabel('nu(mHz)')
    plt.title("Power spectrum for the sun for the {}th layer".format(y))
    plt.savefig(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/save_fig_k_f_{}_density.pdf'.format(y))

def save_3D_power_spectrum(vmod = '02',directory_path = r'/dev/shm/romainmu_save/remap_datacube', grid_name = 'sun'):
    list_snapshot,freq_k=get_turbulent_spectrum_density.get_turbulent_spectrum_k_tau_3D('sun','02',r'/dev/shm/romainmu_save/remap_datacube',True,False,True,end_file_name = '.dat')
    separation = get_separation.get_separation()
    time_step = f90nml.read(directory_path+separation+"input"+vmod+".txt")['IO']['tsnap']*100 #s
    freq_f = np.fft.fftfreq(len(list_snapshot),time_step)
    freq_f = np.fft.fftshift(freq_f)
    freq_f *= 1000 #hz to mhz
    freq_k *= 1000 #passing from km^-1 to Mm^-1
    write_dat_power_spectrum(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/power_spectrum_datacube.dat',list_snapshot,freq_f,freq_k)
    
# function to display a specific ui(f,t) with a definite layer
def visual_k_t(y: int,vmod = '02',directory_path = r'/dev/shm/romainmu_save/remap_datacube', grid_name = 'sun'):
    list_snapshot,freq_k=get_turbulent_spectrum_density.get_turbulent_spectrum_k_tau_new('sun','02',r'/dev/shm/romainmu_save/remap_datacube',False,y,True,False,True)
    freq_k *= 1000
    separation = get_separation.get_separation()
    time_step = f90nml.read(directory_path+separation+"input"+vmod+".txt")['IO']['tsnap']*100 #s
    freq_t = np.arange(len(list_snapshot))*time_step
    print("peparing to save")
    fig = plt.figure()
    ax = plt.axes()
    pdf_save_path =r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file'
    extent = (min(freq_t), max(freq_t), min(freq_k), max(freq_k))
    tau = np.loadtxt(r'/dev/shm/romainmu_save/remap_datacube/sun_02_scale_remap.txt')
    if not os.path.exists(pdf_save_path):
        os.makedirs(pdf_save_path)
    im = ax.imshow(list_snapshot[:,:,1].T, origin='lower', aspect='auto', extent=extent, norm='log')
    plt.colorbar(im)
    ax.set_xlabel('t(s)')
    ax.set_ylabel('k(Mm^-1)')
    ax.set_ylim(min(freq_k), max(freq_k))
    ax.set_xlim(min(freq_t), max(freq_t))
    plt.title("k depending on t for the sun  for the {}th layer".format(y))
    plt.savefig(pdf_save_path+'/save_fig_k_t_{}_density.pdf'.format(y))

# function to display a specific f(k,y) with a definite layer
def visual_k_y():
    depth = read_meshfile_Lv2.read_meshfile('sun','02', noghost=True, choice='detailed',msh_path=r'/dev/shm/romainmu_save/remap_datacube/sun02.msh')['ydn']
    for k in range(50):
        t=k
        if t<400:
            list_snapshot,freq_k=get_turbulent_spectrum_density.get_turbulent_spectrum_k_y('sun','02',r'/dev/shm/romainmu_save/remap_datacube/sun02_00{}_remap.dat'.format(600+k))
        else:
            list_snapshot,freq_k=get_turbulent_spectrum_density.get_turbulent_spectrum_k_y('sun','02',r'/dev/shm/romainmu_save/remap_datacube/sun02_0{}_remap.dat'.format(600+k))
        if k==0:
            list_snap_save =  np.zeros((230,*np.shape(list_snapshot)))
        list_snap_save[k] = list_snapshot
    depth = read_meshfile_Lv2.read_meshfile('sun','02', noghost=True, choice='detailed',msh_path=r'/dev/shm/romainmu_save/remap_datacube/sun02.msh')['ydn']
    freq_k /= (abs(max(depth)-min(depth)))
    print("preparing to save")
    fig = plt.figure()
    ax = plt.axes()
    depth = read_meshfile_Lv2.read_meshfile('sun','02', noghost=True, choice='detailed',msh_path=r'/dev/shm/romainmu_save/remap_datacube/sun02.msh')['ydn']
    pdf_save_path =r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file'
    extent = (min(freq_k), max(freq_k), min(depth) , max(depth))
    if not os.path.exists(pdf_save_path):
        os.makedirs(pdf_save_path)
    im = ax.imshow(np.mean(list_snap_save[:,:,:],axis=0), origin='lower', aspect='auto', extent=extent, norm='log')
    plt.colorbar(im)
    ax.invert_yaxis()
    ax.set_ylabel('depth (Mm)')
    ax.set_xlabel('k(Mm^-1)')
    plt.title("k depending on y for the sun  for a snapshot")
    fig, ax = plt.subplots()
    ax.plot(freq_k,np.mean(list_snap_save[:,220,:],axis=0))
    plt.title("power spectrum for a depth of {}Mm".format(depth[220]))
    plt.xlabel("spatial frequency (Mm^-1)")
    plt.ylabel("amplitude")
    ax.set_yscale('log')
    ax.plot(freq_k,np.mean(list_snap_save[:,220,:],axis=0))
    plt.savefig(pdf_save_path+'/save_fig_k_y_{}_density.pdf'.format(220))
    fig, ax = plt.subplots()
    ax.plot(freq_k,np.mean(list_snap_save[:,180,:],axis=0))
    plt.title("power spectrum for a depth of {}Mm".format(depth[180]))
    plt.xlabel("spatial frequency (Mm^-1)")
    plt.ylabel("amplitude")
    ax.set_yscale('log')
    plt.savefig(pdf_save_path+'/save_fig_k_y_{}_density.pdf'.format(180))
    fig, ax = plt.subplots()
    ax.plot(freq_k,np.mean(list_snap_save[:,180,:],axis=0))
    ax.plot(freq_k,np.mean(list_snap_save[:,220,:],axis=0))
    plt.title("power spectrum for a depth of both".format(depth[180]))
    plt.xlabel("spatial frequency (Mm^-1)")
    plt.ylabel("amplitude")
    ax.set_yscale('log')
    plt.savefig(pdf_save_path+'/save_fig_k_y_both_density.pdf')
def visual_tau_x_z_f_mean(y: int):
    
    list_snapshot,freq_f,x,z = get_turbulent_spectrum_density.get_turbulent_spectrum_omega_x_z('sun','02',r'/dev/shm/romainmu_save/remap_datacube',True,True,y,True)
    freq_f *= 1000 #convertion de Hz en mHz
    fig = plt.figure()
    ax = plt.axes()
    extent = (min(x), max(x), min(freq_f)/1000, max(freq_f)/1000)
    list_snapshot = np.mean(list_snapshot,axis=(-1,-2))
    print(list_snapshot)
    print(np.shape(list_snapshot))
    f = open('/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/lorentz fit/save_fft_t_density_{}.txt'.format(y),'w')
    for ii in range(np.shape(list_snapshot)[0]):
        f.write("{}\t{}\n".format(freq_f[ii],float(list_snapshot[ii])))
    f.close()
    print('start to show the figure')
    im = plt.plot(freq_f,list_snapshot[:])
    ax.set_yscale('log')
    ax.set_xlabel('f (mHz)')
    ax.set_ylabel('amplitude')
    ax.set_xlim(0,6)
    ax.set_title("power spectrum averaged over an y layer")
    plt.savefig(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/av_temporal_fft_layer{}_density.pdf'.format(y))
    print("its overrr")
    
def visual_tau_x_z_f(y: int):
    
    list_snapshot,freq_f,x,z = get_turbulent_spectrum_density.get_turbulent_spectrum_omega_x_z('sun','02',r'/dev/shm/romainmu_save/remap_datacube',True,True,y,True)
    freq_f *= 1000 #convertion from Hz to mHz
    fig = plt.figure()
    ax = plt.axes()
    extent = (min(x), max(x), min(freq_f), max(freq_f))
    f = open('/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/save_fft_t.txt','w')
    for ii in range(len(list_snapshot[:,100,100])):
        f.write("{}\t{}\n".format(freq_f[ii],float(list_snapshot[ii,100,100])))
    f.close()
    print('start to show the figure')
    im = plt.plot(freq_f,list_snapshot[:,100,100])
    ax.set_yscale('log')
    ax.set_xlabel('f (mHz)')
    ax.set_ylabel('amplitude')
    ax.set_xlim(0,max(freq_f))
    ax.set_title("power spectrum in a cell at the 90th layer")
    plt.savefig(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/temporal_fft_layer{}_density.pdf'.format(y))
    print("its overrr")
    
def read_density_file(args):
    """Helper function for multiprocessing"""
    idx, grid_name, vmod, dat_path = args
    density = read_dat_Lv3.read_dat(grid_name, vmod, dat_path, 'density')
    return idx, density

def density_layer_t(y: int):
    directory_path = r'/dev/shm/romainmu_save/remap_datacube'
    dir_list = sorted(os.listdir(directory_path))
    separation = get_separation.get_separation()
    
    # Filter for remap files
    remap_files = [ii for ii in dir_list if ii.endswith("_remap.dat")]
    nb_dat_in_file = len(remap_files)
    
    # Initialize output array
    list_snapshot = np.zeros((nb_dat_in_file, 240, 230, 240))
    
    # Prepare arguments for multiprocessing
    tasks = []
    for idx, ii in enumerate(remap_files):
        dat_path = directory_path + separation + ii
        tasks.append((idx, 'sun', '02', dat_path))
    
    # Multiprocess reading
    max_processes = max(multiprocessing.cpu_count(),100)
    with multiprocessing.Pool(processes=max_processes) as pool:
        results = pool.map_async(read_density_file, tasks)

    # Populate array from results
    for idx, density in results:
        list_snapshot[idx, :] = get_turbulent_spectrum_density.complex_norm_squared(density)
    #now that we have the density for every datacube let's plot it depending on time and the av        
    x = read_meshfile_Lv2.read_meshfile('sun','02', noghost=True, choice='detailed',msh_path=r'/dev/shm/romainmu_save/remap_datacube/sun02.msh')['xdn']
    z = read_meshfile_Lv2.read_meshfile('sun','02', noghost=True, choice='detailed',msh_path=r'/dev/shm/romainmu_save/remap_datacube/sun02.msh')['zdn']
    fig = plt.figure()
    ax = plt.axes()
    extent = (min(x), max(x), min(z), max(z))
    im = ax.imshow(list_snapshot[0,:,y,:],origin='lower', extent=extent, aspect='auto')
    fig.colorbar(im, ax=ax)
    ax.set_xlabel('x (Mm)')
    ax.set_ylabel('z (Mm)')
    print('start to show the figure')
    def init():
        im = ax.imshow(list_snapshot[0,:,y,:],origin='lower', extent=extent, aspect='auto',)
    def animate(j):
        # ax.clear()
        im = ax.imshow(list_snapshot[j,:,y,:],origin='lower', extent=extent, aspect='auto')
        ax.set_title(f'showing density for t= {j*30}')
  

    anim = animation.FuncAnimation(fig, animate, init_func=init,frames=len(len(list_snapshot)), interval=1000)
    anim.save(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/density over time.mp4')
    list_snapshot = np.sum(list_snapshot, axis=0).tolist()
    fig = plt.figure()
    ax = plt.axes()
    extent = (min(x), max(x), min(z), max(z))
    im = ax.imshow(list_snapshot[0,:,y,:],origin='lower', extent=extent, aspect='auto')
    fig.colorbar(im, ax=ax)
    ax.set_xlabel('x (Mm)')
    ax.set_ylabel('z (Mm)')
    print('start to show the figure av')
    plt.title("av density of the 70th layer")
    plt.savefig(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/av density of the 70th layer.pdf')
    print("its overrr")
    
def show_fft_t_post_mean(y: int):
    array,freq_f = get_turbulent_spectrum_density.get_turbulent_spectrum_k_omega_after_av('sun','02',r'/dev/shm/romainmu_save/remap_datacube',y,True,for_plot=True)
    fig = plt.figure()
    ax = plt.axes()
    print('start to show the figure')
    im = plt.plot(freq_f*1000,array)
    ax.set_yscale('log')
    ax.set_xlim(0,0.01*1000)
    ax.set_xlabel('f (mHz)')
    ax.set_ylabel('amplitude')
    ax.set_title("power spectrum (density) of an average density of a layer (y=90)")
    plt.savefig(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/temporal_fft_layer{}_density_test.pdf'.format(y))
    print("its overrr")