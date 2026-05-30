#!/usr/bin/env python
# coding: utf-8

# In[1]:


# Physical constants (ALL in cgs unit).
# If not otherwise specified, values are taken from 
# the 2010 version of Particle physics booklet.
def glo_phys_const():
    
    # Gravitational constant.
    global G_CONST
    G_CONST = 6.67428e-8
    # Stefan-Boltzmann constant.
    global SB_CONST
    SB_CONST = 5.6704e-5
    # Speed of light.
    global C_LIGHT
    C_LIGHT = 2.99792458e10
    # Solar radius (Prsa 2016).
    global R_SUN
    R_SUN = 6.957e+10
    # MESA solar radius.
    global R_SUN_MESA
    R_SUN_MESA = 6.9598e10
    # GARSTEC solar radius, defined in globals.F90
    global R_SUN_GARS
    R_SUN_GARS = 6.95508e10
    # MESA solar mass.
    global M_SUN_MESA
    M_SUN_MESA = 1.9892e33
    # GARSTEC solar mass.
    global M_SUN_GARS
    M_SUN_GARS = 1.9891e33
    # Planck constant
    global H_PLANCK
    H_PLANCK = 6.62606896e-27
    # Boltzmann constant.
    global KB_CONST
    KB_CONST = 1.3806504e-16
    # Avogadro constant.
    global NA_CONST
    NA_CONST = 6.02214179e+23
    # Astronomical unit 
    # Note: the value is the same between Prsa 2016 and Particle physics booklet.
    global AU
    AU = 1.495978707e+13
    
    # Basic atomic data, atomic weight from particle physics booklet.
    global dic_atom
    dic_atom = {
    'H':   {'Z': 1,  'weight': 1.00794},
    'He':  {'Z': 2,  'weight': 4.002602},
    'Li':  {'Z': 3,  'weight': 6.941},
    'Be':  {'Z': 4,  'weight': 9.012182},
    'B':   {'Z': 5,  'weight': 10.811},
    'C':   {'Z': 6,  'weight': 12.0107},
    'N':   {'Z': 7,  'weight': 14.0067},
    'O':   {'Z': 8,  'weight': 15.9994},
    'F':   {'Z': 9,  'weight': 18.9984032},
    'Ne':  {'Z': 10, 'weight': 20.1797},
    'Na':  {'Z': 11, 'weight': 22.98976928},
    'Mg':  {'Z': 12, 'weight': 24.3050},
    'Al':  {'Z': 13, 'weight': 26.9815386},
    'Si':  {'Z': 14, 'weight': 28.0855},
    'P':   {'Z': 15, 'weight': 30.973762},
    'S':   {'Z': 16, 'weight': 32.065},
    'Cl':  {'Z': 17, 'weight': 35.453},
    'Ar':  {'Z': 18, 'weight': 39.948},
    'K':   {'Z': 19, 'weight': 39.0983},
    'Ca':  {'Z': 20, 'weight': 40.078},
    'Sc':  {'Z': 21, 'weight': 44.955912},
    'Ti':  {'Z': 22, 'weight': 47.867},
    'V':   {'Z': 23, 'weight': 50.9415},
    'Cr':  {'Z': 24, 'weight': 51.9961},
    'Mn':  {'Z': 25, 'weight': 54.938045},
    'Fe':  {'Z': 26, 'weight': 55.845},
    'Co':  {'Z': 27, 'weight': 58.933195},
    'Ni':  {'Z': 28, 'weight': 58.6934},
    'Cu':  {'Z': 29, 'weight': 63.546},
    'Zn':  {'Z': 30, 'weight': 65.38},
    'Ga':  {'Z': 31, 'weight': 69.723},
    'Ge':  {'Z': 32, 'weight': 72.64},
    'As':  {'Z': 33, 'weight': 74.92160},
    'Se':  {'Z': 34, 'weight': 78.96},
    'Br':  {'Z': 35, 'weight': 79.904},
    'Kr':  {'Z': 36, 'weight': 83.798},
    'Rb':  {'Z': 37, 'weight': 85.4678},
    'Sr':  {'Z': 38, 'weight': 87.62},
    'Y':   {'Z': 39, 'weight': 88.90585},
    'Zr':  {'Z': 40, 'weight': 91.224},
    'Nb':  {'Z': 41, 'weight': 92.90638},
    'Mo':  {'Z': 42, 'weight': 95.96},
    'Ru':  {'Z': 43, 'weight': 101.07},
    'Rh':  {'Z': 44, 'weight': 102.90550},
    'Pd':  {'Z': 45, 'weight': 106.42},
    'Ag':  {'Z': 46, 'weight': 107.8682},
    'Cd':  {'Z': 47, 'weight': 112.411},
    'In':  {'Z': 48, 'weight': 114.818},
    'Sn':  {'Z': 49, 'weight': 118.710},
    'Sb':  {'Z': 50, 'weight': 121.760},
    'Te':  {'Z': 51, 'weight': 127.60},
    'I':   {'Z': 52, 'weight': 126.90447},
    'Xe':  {'Z': 53, 'weight': 131.293},
    'Cs':  {'Z': 54, 'weight': 132.9054519},
    'Ba':  {'Z': 55, 'weight': 137.327},
    'La':  {'Z': 56, 'weight': 138.90547},
    'Ce':  {'Z': 57, 'weight': 140.116},
    'Pr':  {'Z': 58, 'weight': 140.90765},
    'Nd':  {'Z': 59, 'weight': 144.242},
    'Sm':  {'Z': 60, 'weight': 150.36},
    'Eu':  {'Z': 61, 'weight': 151.964},
    'Gd':  {'Z': 62, 'weight': 157.25},
    'Tb':  {'Z': 63, 'weight': 158.92535},
    'Dy':  {'Z': 64, 'weight': 162.500},
    'Ho':  {'Z': 65, 'weight': 164.93032},
    'Er':  {'Z': 66, 'weight': 167.259},
    'Tm':  {'Z': 67, 'weight': 168.93421},
    'Yb':  {'Z': 68, 'weight': 173.054},
    'Lu':  {'Z': 69, 'weight': 174.9668},
    'Hf':  {'Z': 70, 'weight': 178.49},
    'Ta':  {'Z': 71, 'weight': 180.94788},
    'W':   {'Z': 72, 'weight': 183.84},
    'Re':  {'Z': 73, 'weight': 186.207},
    'Os':  {'Z': 74, 'weight': 190.23},
    'Ir':  {'Z': 75, 'weight': 192.217},
    'Pt':  {'Z': 76, 'weight': 195.084},
    'Au':  {'Z': 77, 'weight': 196.966569},
    'Hg':  {'Z': 78, 'weight': 200.59},
    'Tl':  {'Z': 79, 'weight': 204.3833},
    'Pb':  {'Z': 80, 'weight': 207.2},
    'Bi':  {'Z': 81, 'weight': 208.98040},
    'Th':  {'Z': 82, 'weight': 232.03806},
    'U':   {'Z': 83, 'weight': 238.02891}
    }


# In[ ]:




