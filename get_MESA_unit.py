import numpy as np

# attention unite en mks a convertir en cgs ?
# this function takes an index of metallicity ( [Fe/H] ) and convert it in dex 
def Z_to_dex(Z :float):
    Z_sun =  0.0187 # see The chemical make-up of the Sun: A 2020 vision, Asplund (https://www.aanda.org/10.1051/0004-6361/202140445)
    dex = np.log10(Z/Z_sun)
    return dex

# this function take the dex index and return the metallicity of the star ( [Fe/H] )
def dex_to_Z(dex: float):
    Z_sun =  0.0187 
    Z = Z_sun*10**dex
    return Z

#return the logg of a star depending on the input (all the unite are in solar basis)
def log_g(log_r: float, mass:float):
    log_gsun = 2.438065471 # made it by hand with standard value for the sun
    log_gstar = log_gsun +np.log10(mass)-2*log_r
    return log_gstar

print(log_g(0,1))