import matplotlib.pyplot as plt
import get_separation
import read_dat_Lv3
import numpy as np
import get_turbulent_spectrum_ui
from matplotlib import animation
import os
import multiprocessing
import get_av_speed_layer
import get_Pturb_Lv5
import write_dat_power_spectrum
import get_turbulent_spectrum_density
import f90nml
def visual_kx_kz_t(i: int, y: int):
    list_snapshot,freq_f,freq_kx,freq_kz=get_turbulent_spectrum_ui.get_turbulent_spectrum_t_kx_kz('sun','02',r'/dev/shm/romainmu_save/remap_datacube/ui_datacubes',True,False,True,y)
    freq_kx *= 1000
    freq_kz *= 1000
    fig = plt.figure()
    ax = plt.axes()
    extent = (min(freq_kz), max(freq_kz), min(freq_kx), max(freq_kx))
    im = ax.imshow(list_snapshot[0,i,:,:],origin='lower', extent=extent, aspect='auto')
    fig.colorbar(im, ax=ax)
    extent = (min(freq_kz), max(freq_kz), min(freq_kx), max(freq_kx))
    ax.set_xlabel('kz(Mm^-1)')
    ax.set_ylabel('kx(Mm^-1)')
    print('start to display')
    def init():
        im = ax.imshow(list_snapshot[0,i,:,:],origin='lower', extent=extent, aspect='auto',norm='log')
        plt.savefig(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/first_frame_kx_kz.pdf')
        print("print first frame saved")
    def animate(j):
        # ax.clear()
        im = ax.imshow(list_snapshot[j,i,:,:],origin='lower', extent=extent, aspect='auto',norm='log')
        ax.set_title(f'vy spatial fourier transform for t = {30*j}s at CMD = 4,65*10^17g/cm^2')

    #anim = animation.FuncAnimation(fig, animate, init_func=init,frames=len(freq_f), interval=100, repeat = False)
    ax.set_title(f'vy spatial fourier transform for 70th layer')
    im = ax.imshow(list_snapshot[1000,i,:,:],origin='lower', extent=extent, aspect='auto',norm='log')
    plt.savefig(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/1000th_frame_kx_kz_vy.pdf')
    print("print first frame saved")
    print('start to play')
    #anim.save(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/plot_kx_kz_t_{}.mp4'.format(y),fps=10,dpi=300)
    print("its overrr")
    
# function to display a specific ui(f,t) with a definite layer
def visual_k_f(i: str,vmod = '02',directory_path = r'/dev/shm/romainmu_save/remap_datacube/ui_datacubes', grid_name = 'sun',save_path=r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file' ):
    
    list_snapshot,freq_k=get_turbulent_spectrum_density.get_turbulent_spectrum_k_tau_3D(grid_name,vmod,directory_path,True,False,True,end_file_name = 'u'+i+'.dat')
    separation = get_separation.get_separation()
    time_step = f90nml.read(directory_path+separation+"input"+vmod+".txt")['IO']['tsnap'] * 100 #s
    freq_f = np.fft.fftfreq(len(list_snapshot),time_step)
    freq_f = np.fft.fftshift(freq_f)
    freq_f *= 1000 #hz to mhz
    for ii in range(len(freq_f)):
        list_snapshot[ii] = list_snapshot[ii]+list_snapshot[-ii]
    freq_f = freq_f[len(freq_f)//2:]
    list_snapshot = list_snapshot[len(freq_f)//2:]
    write_dat_power_spectrum.write_dat_1_scalar_Lv0(save_path+separation+grid_name+vmod+"power_spectrum_u"+i+".dat",list_snapshot,freq_f,freq_k)
    y=90
    fig = plt.figure()
    ax = plt.axes()
    extent = (min(freq_k), max(freq_k), min(freq_f), max(freq_f))
    im = ax.imshow(list_snapshot[:,:,y], origin='lower', aspect='auto', extent=extent, norm='log')
    plt.colorbar(im)
    ax.set_xlabel('k(Mm^-1)')
    ax.set_ylabel('nu(mHz)')
    ax.set_xlim(0, 2)
    ax.set_ylim(0,6)
    plt.title("Power spectrum of k depending on nu for the sun for the {}th layer".format(y))
    plt.savefig(save_path+separation+grid_name+vmod+'save_fig_k_f_{}_u{}.pdf'.format(y,i))
    
# function to display a specific ui(f,t) with a definite layer
def visual_k_t(i: int,y: int):
    list_snapshot,freq_k=get_turbulent_spectrum_ui.get_turbulent_spectrum_k_tau_new('sun','02',r'/dev/shm/romainmu_save/remap_datacube/ui_datacubes',False,y,True,False,True)
    freq_t = np.arange(len(list_snapshot))*30
    freq_k *= 1000
    print("peparing to save")
    fig = plt.figure()
    ax = plt.axes()
    pdf_save_path =r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file'
    extent = (min(freq_t), max(freq_t), min(freq_k), max(freq_k))
    tau = np.loadtxt(r'/dev/shm/romainmu_save/remap_datacube/sun_02_scale_remap.txt')
    if not os.path.exists(pdf_save_path):
        os.makedirs(pdf_save_path)
    im = ax.imshow(list_snapshot[:,i,:,1].T, origin='lower', aspect='auto', extent=extent, norm='log')
    plt.colorbar(im)
    ax.set_xlabel('t(s)')
    ax.set_ylabel('k(Mm^-1)')
    ax.set_ylim(min(freq_k), max(freq_k))
    ax.set_xlim(min(freq_t), max(freq_t))
    plt.title("vy k_t figure for the 70th layer ")
    plt.savefig(pdf_save_path+'/save_fig_k_t_{}_on_{}.pdf'.format(y,i))
    
def visual_tau_x_z_f_mean_layer(i: int,y: int):
    
    list_snapshot,freq_f,x,z = get_turbulent_spectrum_ui.get_turbulent_spectrum_omega_x_z('sun','02',r'/dev/shm/romainmu_save/remap_datacube/ui_datacubes',True,True,y,True)
    freq_f *= 1000 #convertion de Hz en mHz
    fig = plt.figure()
    print(np.shape(list_snapshot))
    ax = plt.axes()
    extent = (min(x), max(x), min(freq_f), max(freq_f))
    list_snapshot = np.mean(list_snapshot,axis=(-1,-2))
    f = open('/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/save_fft_t.txt','w')
    for ii in range(len(list_snapshot[:,i])):
        f.write("{}\t{}\n".format(freq_f[ii],float(list_snapshot[ii,1])))
    f.close()
    print('start to show the figure')
    im = plt.plot(freq_f,list_snapshot[:,i])
    ax.set_yscale('log')
    ax.set_xlabel('f (mHz)')
    ax.set_xlim(1,6)
    ax.set_ylabel('amplitude')
    ax.set_xlim(0,max(freq_f))
    ax.set_title("averaged velocity frequency over an y layer ")
    plt.savefig(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/av_temporal_fft_over_layer{}_vy.pdf'.format(y))
    print("its overrr")
    
def visual_tau_x_z_f(i: int,y: int):
    
    list_snapshot,freq_f,x,z = get_turbulent_spectrum_ui.get_turbulent_spectrum_omega_x_z('sun','02',r'/dev/shm/romainmu_save/remap_datacube/ui_datacubes',True,True,y,True)
    fig = plt.figure()
    freq_f *= 1000
    ax = plt.axes()
    extent = (min(x), max(x), min(freq_f), max(freq_f))
    f = open('/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/save_fft_t.txt','w')
    for ii in range(len(list_snapshot[:,i,100,100])):
        f.write("{}\t{}\n".format(freq_f[ii],float(list_snapshot[ii,1,100,100])))
    f.close()
    print('start to show the figure')
    im = plt.plot(freq_f,list_snapshot[:,i,100,100])
    ax.set_yscale('log')
    ax.set_xlabel('f (mHz)')
    ax.set_ylabel('amplitude')
    ax.set_xlim(0,max(freq_f))
    ax.set_title("velocity frequency for a cell vy")
    plt.savefig(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/cell_fft_layer{}_vy.pdf'.format(y))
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
    max_processes = min(multiprocessing.cpu_count(),300)
    with multiprocessing.Pool(processes=max_processes) as pool:
        results = pool.map(read_density_file, tasks)

    # Populate array from results
    for idx, density in results:
        list_snapshot[idx, :] = get_turbulent_spectrum_ui.complex_norm_squared(density)
    #now that we have the density for every datacube let's plot it depending on time and the av        
    x = np.arange(240)*0.0251330833333
    z = np.arange(240)*0.0251330833333
    fig = plt.figure()
    ax = plt.axes()
    extent = (min(x), max(x), min(z), max(z))
    im = ax.imshow(list_snapshot[0,:,y,:],origin='lower', extent=extent, aspect='auto')
    fig.colorbar(im, ax=ax)
    ax.set_xlabel('x (Mm)')
    ax.set_ylabel('z (Mm)')
    print('start to show the figure')
    def init():
        im = ax.imshow(list_snapshot[0,:,y,:],origin='lower', extent=extent, aspect='auto')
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

def show_av_speed():
    speed_column = get_av_speed_layer.get_av_plan_file('sun','02',r'/dev/shm/romainmu_save/remap_datacube/ui_datacubes',True,1)
    tau = np.loadtxt(r'/dev/shm/romainmu_save/remap_datacube/sun_02_scale_remap.txt')
    tau = tau[5:-5]
    plt.title("av plan and time speed over the CMD")
    plt.plot(tau,speed_column)
    plt.savefig(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/av_speed_to_verrify_vy.pdf')
    print("its overrr")

def show_av_pressure():
    av_pturb = get_Pturb_Lv5.get_Pturb('sun','02',r'/dev/shm/romainmu_save/remap_datacube/sun02_01036_remap.dat',fix=False)
    tau = np.loadtxt(r'/dev/shm/romainmu_save/remap_datacube/sun_02_scale_remap.txt')
    tau = tau[5:-5]
    plt.title("av Pturb and time speed over the CMD")
    plt.plot(tau,av_pturb)
    plt.savefig(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/av_pturb.pdf')
    print("its overrr")
    
def visual_tau_x_z_f_mean(grid_name: str, vmod: str, directory_file: str, directory_save: str):
    list_coo = ['x','y','z']
    for ii in list_coo:
        list_snapshot,freq_f,x,z = get_turbulent_spectrum_density.get_turbulent_spectrum_omega_x_z_speed(grid_name,vmod,directory_file,True,True,True,ii+'.dat')
        freq_f *= 1000 #convertion de Hz en mHz
        list_snapshot = np.mean(list_snapshot,axis=(-1,-3))
        for y in range(230):
            f = open(os.path.join(directory_save,'u'+ii+'_fit','save_fft_t_u'+ii+'_{}.txt'.format(y)),'w')
            for jj in range(np.shape(list_snapshot)[0]):
                f.write("{}\t{}\n".format(freq_f[jj],np.real(list_snapshot[jj,y])))
            f.close()
    return 1