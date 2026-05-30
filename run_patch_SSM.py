# %%
import os
import numpy as np
import matplotlib.pyplot as plt
import glo_para_Lv0, write_adipls_model_Lv0, patch_SSM_Lv7
from scipy import interpolate

#script that write a patch amdl file joining the 3D data and 1D data from stagger and ..
#1 grid_name type of star e.g 'sun'
#2 vmod version type e.g '02'
#3 num_ss number of snapshot from 3D simulation 
#4 av_data_dir directory containing the averaged value from write_hav_multi_ss_Lv6.py
#5 amdl_path path to the amdl 1D model to combine 
def run_patch_SSM(grid_name: str,vmod: str,num_ss: int,dir_path:str,av_data_dir = r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/AMDL_file',amdl_path = r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/AMDL_file/amdl.modelS.for',fgong_path= os.path.join(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/AMDL_file', 'fgong.l5bi.d.15'),plot = False):
    # %%
    # Default font size in plot.
    plt.rc('font', size=12)

    # %%
    def bridge_data(dic_mod_atm: dict, dic_mod_in: dict, \
    index_lb: int, index_ub: int, choice: str):
        
        x_a = dic_mod_atm['x']
        x_i = dic_mod_in['x']
        var_a = dic_mod_atm[choice]
        var_i = dic_mod_in[choice]
        
        x_ub = x_a[index_ub]
        index_im = dic_mod_in['index_im']
        
        if x_i[1]>x_i[0]:
            x_i = x_i[::-1]
            var_i = var_i[::-1] 
            index_im = len(x_i) - index_im

        
        x_lb = x_i[index_im+index_lb]

        x_bridge = np.concatenate((x_a[index_ub-5:index_ub], \
        x_i[index_im+index_lb:index_im+index_lb+10]))
        f_bridge = np.concatenate((var_a[index_ub-5:index_ub], \
        var_i[index_im+index_lb:index_im+index_lb+10]))
        
        # Spline interpolation.
        func_bridge = interpolate.splrep(x_bridge[::-1], f_bridge[::-1], k=3, s=0)
        
        # From surface to center.
        x_smooth = np.concatenate((x_a[index_ub:], x_i[index_im:index_im+index_lb+1]))
        arr_smooth = interpolate.splev(x_smooth, func_bridge, der=0)
        
        return x_smooth, arr_smooth

    # %%

    corr_turb = 'gas_Gamma'
    P_choice = 'Ptot' #'Pther'
    
    lst_3D_quan = list(['ym', 'T', 'rho', 'Pther', 'Pturb', 'Ptot', 'grad_ad', 'Gamma_ad'])

    # %%
    dic_mod_atm, dic_amdl = patch_SSM_Lv7.patch_SSM(grid_name=grid_name, vmod=vmod, \
    num_ss=num_ss, amdl_path=amdl_path, mean3D_dir=av_data_dir, mean3D_hdf5=False, \
    lst_3D_quan=lst_3D_quan, corr_turb=corr_turb, P_choice=P_choice, \
    plot=plot, output_3D_mr_only=False,dir_path=dir_path)

    # %%
    x_a = dic_mod_atm['x']
    x_i = dic_amdl['x']
    index_im = dic_amdl['index_im']

    # %%
    index_A2_ub = -5
    index_A2_lb = 10

    index_A4_ub = -8
    index_A4_lb = 50

    x_A2_smooth, arr_A2_smooth = bridge_data(\
    dic_mod_atm=dic_mod_atm, dic_mod_in=dic_amdl, \
    index_lb=index_A2_lb, index_ub=index_A2_ub, choice='A2')

    x_A4_smooth, arr_A4_smooth = bridge_data(\
    dic_mod_atm=dic_mod_atm, dic_mod_in=dic_amdl, \
    index_lb=index_A4_lb, index_ub=index_A4_ub, choice='A4')

    # %%
    plt.plot(x_i[index_im:index_im-260:-1], dic_amdl['A2'][index_im:index_im-260:-1], \
    'b+', label='Interior')
    plt.plot(x_a, dic_mod_atm['A2'], 'r*', label='Atmosphere')
    plt.plot(x_A2_smooth, arr_A2_smooth, 'c+', label='Transition')
    plt.xlim([0.9955,0.998])
    plt.ylim([700,1200])
    plt.xlabel('x')
    plt.ylabel('A2')
    plt.title('Patched Value of A2 depending on it dpeth')
    plt.legend()
    plt.show()
    plt.savefig('A2.pdf')
    plt.close()

    # %%
    plt.plot(x_i[index_im:index_im-260:-1], dic_amdl['A4'][index_im:index_im-260:-1], \
    'b+', label='Interior')
    plt.plot(x_a, dic_mod_atm['A4'], 'r*', label='Atmosphere')
    plt.plot(x_A4_smooth, arr_A4_smooth, 'c+', label='Transition')
    plt.xlim([0.9955,0.998])
    plt.ylim([-10,10])
    plt.xlabel('x')
    plt.ylabel('A4')
    plt.title('Patched Value of A4 depending on it dpeth')
    plt.legend()
    plt.show()
    plt.savefig("A4.pdf")
    plt.close()

    # %%


    # %%
    arr_x_final = np.concatenate( (dic_mod_atm['x'], x_i[index_im-1::-1]) )
    arr_A1_final = np.concatenate( (dic_mod_atm['A1'], dic_amdl['A1'][index_im-1::-1]) )
    arr_A2_final = np.concatenate( (dic_mod_atm['A2'][:index_A2_ub], arr_A2_smooth, \
    dic_amdl['A2'][index_im-index_A2_lb-2::-1]) )
    arr_A3_final = np.concatenate( (dic_mod_atm['A3'], dic_amdl['A3'][index_im-1::-1]) )
    arr_A4_final = np.concatenate( (dic_mod_atm['A4'][:index_A4_ub], arr_A4_smooth, \
    dic_amdl['A4'][index_im-index_A4_lb-2::-1]) )
    arr_A5_final = np.concatenate( (dic_mod_atm['A5'], dic_amdl['A5'][index_im-1::-1]) )

    # %%
    import glo_phys_const_Lv0
    glo_phys_const_Lv0.glo_phys_const()

    # %%
    '''
    ind_cut = 20
    print('Height:', glo_phys_const_Lv0.R_SUN*(arr_x_final[ind_cut] - 1.0) / 1e5)

    arr_x_final  = arr_x_final[ind_cut:]
    arr_A1_final = arr_A1_final[ind_cut:]
    arr_A2_final = arr_A2_final[ind_cut:]
    arr_A3_final = arr_A3_final[ind_cut:]
    arr_A4_final = arr_A4_final[ind_cut:]
    arr_A5_final = arr_A5_final[ind_cut:]
    '''

    # %%
    plt.plot(arr_x_final[200:220], 'b+', label='x')
    plt.legend()
    plt.show()
    plt.savefig("duno.pdf")
    plt.close()

    plt.plot(arr_x_final, arr_A1_final, 'b+', label='A1')
    plt.xlim([0.995,0.998])
    plt.ylim([0.99,1.04])
    plt.legend()
    plt.show()
    plt.savefig("A1_final.pdf")
    plt.close()

    plt.plot(arr_x_final, arr_A2_final, 'b+', label='A2')
    plt.xlim([0.995,0.998])
    plt.ylim([500,1500])
    plt.legend()
    plt.show()
    plt.savefig("A2_final")
    plt.close()

    plt.plot(arr_x_final, arr_A3_final, 'b+', label='A3')
    plt.xlim([0.995,0.998])
    plt.ylim([1.2,1.4])
    plt.legend()
    plt.show()
    plt.savefig("A3_final")
    plt.close()

    plt.plot(arr_x_final, arr_A4_final, 'b+', label='A4')
    plt.xlim([0.9955,0.998])
    plt.ylim([-8,2])
    plt.legend()
    plt.show()
    plt.savefig("A4_final")
    plt.close()

    plt.plot(arr_x_final, np.log10(arr_A5_final), 'b+', label='A5')
    plt.xlim([0.9955,0.998])
    plt.ylim([-5,-3])
    plt.legend()
    plt.show()
    plt.savefig("A5_final")
    plt.close()

    # %%
    dic_amdl_data = dict({'x': arr_x_final, 'A1': arr_A1_final, 'A2': arr_A2_final, \
    'A3': arr_A3_final, 'A4': arr_A4_final, 'A5': arr_A5_final})

    write_adipls_model_Lv0.write_adipls_model(amdl_path=amdl_path, fgong_path=fgong_path, \
    dic_amdl_data=dic_amdl_data, fgong_data_length=16)

    # %%

