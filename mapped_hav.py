# coding: utf-8
#!/usr/bin/env python

"""

With an input set of the horizontal averages of all the variables across
constant geometrical heights, return a FITS file of the horizontal averages
across OTHER constant reference depths.

The input is in the form of a FITS file, which makes it easier to extract
variables.

"""
from __future__ import division
import glob
from tqdm import tqdm
import numpy as np
from astropy.io import fits
import glo_para_Lv0, get_cmd_Lv3, get_tau_Lv5, read_dat_mason, write_to_FITS
import matplotlib.pyplot as plt

### "single" variables = parameters describing a particular cube
### i.e. the first 17 or so lines in the .hav file
single = np.array(['isnap', 'ndep', 't', 'dt', 'nghost', 'uur', 'uul',
                   'uut', 'teff', 'gy', 'lnrbot', 'eebot', 'lnravbot',
                   'eeavbot', 'uxcm', 'uycm', 'uzcm'])

single_format = ['K','K','D6','D6','K','D4','D4','D4','D4','D6','D6','D6',
                 'D6','D6','D6','D6','D6'] #data format for each of the 'single' variables

### variables calculated for horizontal averages across each horizontal surface in the data cube
variables = np.array(['ym', 'ymdn', 'rho', 'e', 'lnr', 'ee', 'tt', 'P',
                      'rhomin', 'rhomax', 'eemin', 'eemax', 'ttmin', 'ttmax', 'Pmin', 'Pmax',
                      'Pel', 'alphaR', 'alphaP', 'alphaS',
                      'px', 'py', 'pz', 'ux', 'uy', 'uz', 'pyup', 'pydn', 'ffpyup', 'ffpydn',
                      'fvisc', 'fkin', 'fconv', 'fei', 'facous', 'frad', 'qq', 'qqr', 'fpoynt',
                      'Bx', 'By', 'Bz', 'Ex', 'Ey', 'Ez'])

glo_para_Lv0.glo_para() #extracting working directory
geo_havs = np.sort(glob.glob(glo_para_Lv0.TEST_DIR+'m*.hav')) #list of paths for .hav files
geo_fits = np.sort(glob.glob(glo_para_Lv0.TEST_DIR+'m*.fits')) #list of paths for .fits files
dats = np.sort(glob.glob(glo_para_Lv0.TEST_DIR+'m*.dat')) #list of paths for .dat files

write_to_FITS.write_FITS(geo_havs)
# this function writes the data in the .hav file into a .fits file for systematic extraction of data
#to avoid errors that arise when using the wrong fits file after running the code twice.

def write_mapped(grid_name, geo_fits, mhd=True): #take as input the horizontal averages across constant geometrical depth, in a FITS file

    for i in tqdm(range(len(geo_fits))): #for each FITS file

        if geo_fits[i][-10:-5] != dats[i][-9:-4]:
            ### assuming the files are named as xxxxx_00000.fits or xxxxx_00000.dat
            return 'The .FITS file and .dat file do not have the same number identifier!'

        table = [] #set up empty table for FITS columns later
        arr_tau_500_hav = [] #for later use - horizontally averaged values for tau_500
        arr_tau_Ross_hav = [] #for later use - horizontally averaged values for tau_Ross

        geo_hav = fits.open(geo_fits[i])[1]
        geo_hav_data = geo_hav.data #obtain the data, organised like a dictionary
        rho = geo_hav_data['rho'] #get rho

        #first add the data corresponding to 'single' variables
        for a in range(len(single)):
            table.append(fits.Column(name=single[a],format=single_format[a],
                                array=np.array(geo_hav_data[single[a]])))

        cmd = get_cmd_Lv3.get_cmd(grid_name,rho) #calculate the column mass density
        table.append(fits.Column(name='cmd', format='D5', array = np.array(cmd))) #add the data corresponding to the column mass density

        if mhd == True:
            sca_rho, vec_p_den, sca_e_den, sca_tt, intensity, sca_e_permass, vec_b = read_dat_mason.read_dat(grid_name, dats[i],'all',noghost=False,mhd=mhd)
        elif mhd == False:
            sca_rho, vec_p_den, sca_e_den, sca_tt, intensity, sca_e_permass = read_dat_mason.read_dat(grid_name, dats[i],'all',noghost=False,mhd=mhd)
        else:
            return 'mhd should either be True or False!'

        arr_tau_500 = get_tau_Lv5.get_tau(grid_name, '500', geo_fits[i], sca_rho, sca_e_permass, sca_tt, arr_taumin=0, noghost=False, output_taumin=False) #calculating tau_500
        arr_tau_Ross = get_tau_Lv5.get_tau(grid_name, 'Ross', geo_fits[i], sca_rho, sca_e_permass, sca_tt, arr_taumin=0, noghost=False, output_taumin=False) #calculating tau_Ross
        ## noghost=False to get a 240x240x240 array; if noghost=True, we get a 240x230x240 array, as 5 layers at the top and bottom of the data cube are removed due to them being ghost zones - to enforce boundary conditions
        if arr_tau_500.shape != arr_tau_Ross.shape:
            return 'The shapes for arr_tau_500 and arr_tau_Ross are NOT the same! Shape for arr_tau_500: ' + str(arr_tau_500.shape) + ' ; Shape for arr_tau_Ross: ' + str(arr_tau_Ross.shape)
        for x in range(arr_tau_500.shape[1]): #i.e. for each vertical slice; same shape for 500 and Ross
            arr_tau_500_hav.append(np.mean(arr_tau_500[:,x,:])) #taking horizontal averages
            arr_tau_Ross_hav.append(np.mean(arr_tau_Ross[:,x,:])) #taking horizontal averages

        table.append(fits.Column(name='500', format='D5', array = np.array(arr_tau_500_hav))) #adding data for horizontally averaged tau_500
        table.append(fits.Column(name='Ross', format='D5', array = np.array(arr_tau_Ross_hav))) #adding data for horizontally averaged tau_Ross

        #finally adding the data corresponding to the other variables
        for a in range(len(variables)):
            table.append(fits.Column(name=variables[a], format='D5',
                                    array=np.array(geo_hav_data[variables[a]])))

        cols = fits.ColDefs(table)
        hdu = fits.BinTableHDU.from_columns(cols)
        hdu.writeto(geo_fits[i],overwrite=True)

#        log_ref_tau, arr_isotau = map_isotau_Lv6.map_isotau(grid_name,quantity='depth', dat_file_name, hav_file_name, linear=False, case='wholebox', log_taumin=-5.0, log_taumax=5.0, num_tau=101, arr_datacube=0)

write_mapped('msun01',geo_fits,mhd=True)


"""
THIS IS TO DO THE INTERPOLATION TO OTHER REFERENCE SCALES ONE BY ONE...

new_scale = 'ross'
#Options: 'cmd' for column mass density,
#         '500' for optical depth at 500nm
#         'Ross' for Rosseland optical depths

### The "single" variables are listed here but they will /NOT/ be included
### in the final FITS file.
single = np.array(['isnap', 'ndep', 't', 'dt', 'nghost', 'uur', 'uul',
                   'uut', 'teff', 'gy', 'lnrbot', 'eebot', 'lnravbot',
                   'eeavbot', 'uxcm', 'uycm', 'uzcm'])

single_format = ['K','K','D6','D6','K','D4','D4','D4','D4','D6','D6','D6',
                 'D6','D6','D6','D6','D6']

variables = np.array(['cmd', 'Ross', '500', 'ym', 'ymdn', 'rho', 'e', 'lnr', 'ee', 'tt', 'P',
                      'rhomin', 'rhomax', 'eemin', 'eemax', 'ttmin', 'ttmax', 'Pmin', 'Pmax',
                      'Pel', 'alphaR', 'alphaP', 'alphaS',
                      'px', 'py', 'pz', 'ux', 'uy', 'uz', 'pyup', 'pydn', 'ffpyup', 'ffpydn',
                      'fvisc', 'fkin', 'fconv', 'fei', 'facous', 'frad', 'qq', 'qqr', 'fpoynt',
                      'Bx', 'By', 'Bz', 'Ex', 'Ey', 'Ez'])

glo_para_Lv0.glo_para()
geo_havs = np.sort(glob.glob(glo_para_Lv0.TEST_DIR+'m*.hav'))
geo_fits = np.sort(glob.glob(glo_para_Lv0.TEST_DIR+'m*.fits')) ## exclude those with cmd in front...
dats = np.sort(glob.glob(glo_para_Lv0.TEST_DIR+'m*.dat'))

write_to_FITS.write_FITS(geo_havs) #to avoid errors that arise when using the wrong fits file after running the code twice.

def write_mapped(grid_name, new_scale, geo_fits, mhd=True): #take as input the horizontal averages across constant geometrical depth, in a FITS file

    if new_scale == 'cmd':

        for i in tqdm(range(len(geo_fits))): #for each FITS file
            table = [] #set up empty table for FITS columns later

            geo_hav = fits.open(geo_fits[i])[1]
            geo_hav_cols = [geo_hav.header[j] for j in range(len(geo_hav.header))] #get existing columns
            geo_hav_data = geo_hav.data #obtain the data, organised like a dictionary
            rho = geo_hav_data['rho'] #get rho

            for a in range(len(single)):
                table.append(fits.Column(name=single[a],format=single_format[a],
                                    array=np.array(geo_hav_data[single[a]])))

            cmd = get_cmd_Lv3.get_cmd(grid_name,rho) #calculate the column mass density
            if new_scale not in geo_hav_cols: #basically if cmd is not in existing data, add to it
                table.append(fits.Column(name=new_scale, format='D5',
                            array = np.array(cmd)))

            for a in range(len(variables)):
                if variables[a] in geo_hav_cols: #so that say, '500' and 'Ross' don't kick up a fuss
                    table.append(fits.Column(name=variables[a], format='D5',
                                            array=np.array(geo_hav_data[variables[a]])))

            cols = fits.ColDefs(table)
            hdu = fits.BinTableHDU.from_columns(cols)

            hdu.writeto(geo_fits[i],overwrite=True)

    elif new_scale == 'Ross' or '500':

        ### first I should call the data cube if needed. Use my function from before, i.e. read_dat_mason.
        ### Should only need to call this ONCE.
        ### Then do the necessary operations as per Yixiao's modules

        for i in tqdm(range(len(geo_fits))):
            arr_tau_hav = []

            if geo_fits[i][-10:-5] != dats[i][-9:-4]:
                return 'The .FITS file and .dat file do not have the same number identifier!'

            if mhd == True:
                sca_rho, vec_p_den, sca_e_den, sca_tt, intensity, sca_e_permass, vec_b = read_dat_mason.read_dat(grid_name, dats[i],'all',noghost=False,mhd=mhd)
            elif mhd == False:
                sca_rho, vec_p_den, sca_e_den, sca_tt, intensity, sca_e_permass = read_dat_mason.read_dat(grid_name, dats[i],'all',noghost=False,mhd=mhd)
            else:
                return 'mhd should either be True or False!'

            table = []

            geo_hav = fits.open(geo_fits[i])[1]
            geo_hav_cols = [geo_hav.header[j] for j in range(len(geo_hav.header))]
            geo_hav_data = geo_hav.data
            #500 or Rosseland optical depth depends on what new_scale is
            arr_tau = get_tau_Lv5.get_tau(grid_name, new_scale, geo_fits[i], sca_rho, sca_e_permass, sca_tt, arr_taumin=0, noghost=False, output_taumin=False)
            ## noghost=False to get a 240x240x240 array.
            for x in range(arr_tau.shape[1]): #i.e. for each vertical slice
                arr_tau_hav.append(np.mean(arr_tau[:,x,:]))

            for a in range(len(single)):
                table.append(fits.Column(name=single[a],format=single_format[a],
                                    array=np.array(geo_hav_data[single[a]])))

            if new_scale not in geo_hav_cols:
                table.append(fits.Column(name=new_scale, format='D5',
                                array = np.array(arr_tau_hav)))

            for a in range(len(variables)):
                if variables[a] in geo_hav_cols:
                    table.append(fits.Column(name=variables[a], format='D5',
                                            array=np.array(geo_hav_data[variables[a]])))

            cols = fits.ColDefs(table)
            hdu = fits.BinTableHDU.from_columns(cols)
            hdu.writeto(geo_fits[i],overwrite=True)

#        log_ref_tau, arr_isotau = map_isotau_Lv6.map_isotau(grid_name,quantity='depth', dat_file_name, hav_file_name, linear=False, case='wholebox', log_taumin=-5.0, log_taumax=5.0, num_tau=101, arr_datacube=0)

    else:
        return 'Invalid reference depth scale. Please specify either of: "cmd", "Ross", or "500".'


write_mapped('msun01',new_scale,geo_fits,mhd=True)
"""
