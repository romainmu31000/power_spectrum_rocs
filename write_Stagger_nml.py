#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os
import f90nml


# In[2]:


# Read an old Stagger-code namelist and write a new one.
# Mandatory input:
# 1. grid_name -- the Stagger-grid we are runing.
# 2. old_nml_path -- the path of the namelist read from.
# 3. old_version -- version number the simulation is start from.
# 4. new_version -- version number of the current simulation.
# 5. initial_inlist -- True means write a namelist for new simulation,
# False means continue an existing simulation.
# Optional:
# 1. desired_ss/tstop -- the desired snapshot number.
# 2. mpi_nx and mpi_nz -- number of subdomain in x,z-direction.
def write_Stagger_nml(grid_name: str, old_nml_path: str, old_version: str, new_version: str, initial_inlist: bool, new_nml_path='', desired_ss='', tsnap='', tstop='', cdt='', cdtd='', cdtr='', mx='', my='', mz='', mpi_nx='', mpi_ny='', mpi_nz='', sx='', sy='', sz='', meshfile='', rbot='', ebot='', t_bbdry='', t_bdry='', do_pdrive='', p_ampl='', p_omega='', p_phase='', do_quench='', eostabfile='', radtabfile='', gy='', t_damp='', do_cool='', nmu='', dtaumax='', do_yrad='', taumin='', taumax='', overwrite=True):
    
    # Read old namelist.
    print('Reading namelist: ', old_nml_path)
    nml = f90nml.read(old_nml_path)['IO']['tsnap']

    #--------------------------IO--------------------------#

    if initial_inlist:
        nml['IO']['iread'] = int(0)
        nml['IO']['iwrite'] = int(0)
        nml['IO']['from'] = grid_name + old_version + '.scr'
    else:
        nml['IO']['iread'] = int(-2)
        nml['IO']['iwrite'] = int(-2)
        nml['IO']['from'] = grid_name + new_version + '.dat'
    
    nml['IO']['file'] = grid_name + new_version + '.dat'

    # tansp is the time interval we save a snapshot.
    if tsnap=='': 
        tsnap = nml['IO']['tsnap']
    else:
        nml['IO']['tsnap'] = tsnap
    
    # tstop controls the time we terminate the simulation.
    if tstop=='': 
        if desired_ss!='':
            tstop = float(desired_ss) * tsnap + tsnap*0.1
        else:
            print('Warning: neither tstop nor desired_ss are specified.')
            print('Empty tstop in inlist.')
        #end if
    
    nml['IO']['tstop'] = tstop

    #--------------------------RUN--------------------------#
    
    # Courant condition
    if cdt!='': nml['RUN']['cdt']  = cdt
    if cdtd!='': nml['RUN']['cdtd']= cdtd
    if cdtr!='': nml['RUN']['cdtr']= cdtr
    
    #-------------------------GRID-------------------------#

    if mx!='': nml['GRID']['mx'] = mx
    if my!='': nml['GRID']['my'] = my
    if mz!='': nml['GRID']['mz'] = mz

    if mpi_nx!='': nml['GRID']['mpi_nx'] = int(mpi_nx)
    if mpi_ny!='': nml['GRID']['mpi_ny'] = int(mpi_ny)
    if mpi_nz!='': nml['GRID']['mpi_nz'] = int(mpi_nz)

    if sx!='': nml['GRID']['sx'] = sx
    if sy!='': nml['GRID']['sy'] = sy
    if sz!='': nml['GRID']['sz'] = sz

    if meshfile!='':
        nml['GRID']['meshfile'] = meshfile
    else:
        if initial_inlist:
            nml['GRID']['meshfile'] = grid_name + old_version + '.msh'
        else:
            nml['GRID']['meshfile'] = grid_name + new_version + '.msh'

    #-------------------------BDRY-------------------------#
    
    # rbot/ebot: density/internal energy density at the bottom of simulation box.
    if rbot!='': nml['BDRY']['rbot'] = rbot
    if ebot!='': nml['BDRY']['ebot'] = ebot
    # t_bbdry ???
    if t_bbdry!='': nml['BDRY']['t_bbdry'] = t_bbdry
    if t_bdry!='': nml['BDRY']['t_bdry'] = t_bdry
        
    # For pdrive experiment.
    if do_pdrive!='': nml['BDRY']['do_pdrive'] = do_pdrive
    if p_ampl!='': nml['BDRY']['p_ampl'] = p_ampl
    if p_omega!='': nml['BDRY']['p_omega'] = p_omega
    if p_phase!='': nml['BDRY']['p_phase'] = p_phase
        
    #-------------------------QUENCH-------------------------#
    
    if (do_quench!=''): nml['QUENCH']['do_quench'] = do_quench
    
    #-------------------------EQOFST-------------------------#

    if eostabfile!='': nml['EQOFST']['eostabfile'] = eostabfile
    if radtabfile!='': nml['EQOFST']['radtabfile'] = radtabfile

    #--------------------------FORCE--------------------------#

    # gy is surface gravity value in simulation unit.
    if gy!='': nml['FORCE']['gy'] = gy
    # t_damp is a factor to dissipate velocity field.
    if t_damp!='': nml['FORCE']['t_damp'] = t_damp

    #--------------------------COOL--------------------------#

    # do_cool: turn on radiative transfer calculation or not?
    if do_cool!='': nml['COOL']['do_cool'] = do_cool
    # Number of polar angles included in radiative transfer calculation.
    if (nmu!=''): nml['COOL']['nmu'] = nmu
    # Solve radiative transfer equations down to this optical depth.
    if dtaumax!='': nml['COOL']['dtaumax'] = dtaumax
    # do_yrad: turn on adaptive mesh refinement for radiative transfer or not?
    if do_yrad!='': nml['COOL']['do_yrad'] = do_yrad
    # Lower and upper tau limit for adaptive mesh refinement
    if taumin!='': nml['COOL']['taumin'] = taumin
    if taumax!='': nml['COOL']['taumax'] = taumax
        
    # mblocks is deprecated hence should not be used anymore.
    try:
        mblocks = nml['COOL'].pop('mblocks')
    except KeyError:
        pass
    #end try
    
    #------------------Write new namelist-------------------#

    if new_nml_path=='':
        if initial_inlist:
            new_nml_path = 'input_init.txt'
        else:
            new_nml_path = 'input_cont.txt'
        #end if
    #end if
    
    # If overwrite is true, existing namelist with same name will be OVERWRITTEN!
    print('Writing namelist: ', new_nml_path)
    f90nml.write(nml, new_nml_path, force=overwrite)
    return


# In[ ]:




