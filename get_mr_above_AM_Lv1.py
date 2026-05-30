#!/usr/bin/env python
# coding: utf-8

# In[2]:


import numpy as np
import matplotlib.pyplot as plt
import glo_phys_const_Lv0
from scipy import integrate, interpolate


# In[3]:


# Input total pressure, return density (both in cgs unit).
def get_rho(func_lnrho_lnP, P: float): 
    
    lnP = np.log(P/1e+5)
    lnrho = interpolate.splev(lnP, func_lnrho_lnP, der=0)
    
    return np.exp(lnrho)*1e-7


# In[4]:


def ODE_RHS(y, PG, M_star, R_phot, func_lnrho_lnP):
    
    # Constants.
    glo_phys_const_Lv0.glo_phys_const()
    G_const = glo_phys_const_Lv0.G_CONST
    
    # Get averaged density in cgs unit
    rho = get_rho(func_lnrho_lnP=func_lnrho_lnP, P=PG/G_const)
    
    # Right hand side of the ODE system.
    return [ (-4.0*np.pi*y[1]**4 / y[0]) * ( R_phot**2 / (G_const*M_star) )**2,     -( y[1]**2 / (y[0]*rho) ) * ( R_phot / (G_const**2 * M_star) ) ]


# # ODE system
# \begin{align}
# \frac{dm}{dP} &= -\frac{4\pi r^4}{Gm},
# \\
# \frac{dr}{dP} &= - \frac{r^2}{Gm\rho(P)}.
# \end{align}
# Numerical form, $q = m/M_{\rm star}$, $x = r/R_{\rm phot}$
# \begin{align}
# \frac{dq}{d(PG)} &= -\frac{4\pi x^4}{q} \left( \frac{R_{\rm phot}^2}{GM} \right)^2,
# \\
# \frac{dx}{d(PG)} &= - \frac{x^2}{q\rho(P)} \frac{R_{\rm phot}}{G^2M}.
# \end{align}
# Initial condition
# \begin{align}
# q_0 &= q(x_{\rm am}), 
# \\
# x_0 &= x_{\rm am}.
# \end{align}

# In[5]:


# Compute (corrected) radius and enclosed mass in the atmosphere part,
# with mass and radius at the atmosphere matching point as initial values.
# Input: 1. dic_AM_info -- dictionary contains information about the 
# atmosphere matching point.
# 2. dic_tav_3D -- dictionary consists averaged 3D data.
# 3. index_3D_mp -- index of the matching point in <3D> model.
# 4. P_choice -- 'Ptot' or 'Pther'
def get_mr_above_AM(dic_AM_info: dict, dic_tav_3D: dict, index_3D_mp: int, P_choice: str, plot: bool):
    
    glo_phys_const_Lv0.glo_phys_const()
    
    # Constants.
    G_const = glo_phys_const_Lv0.G_CONST
    M_star = dic_AM_info['M_star']
    R_phot = dic_AM_info['R_phot']
    
    # Averaged density and total pressure in simulation unit.
    tav_rho = dic_tav_3D['rho']
    tav_P = dic_tav_3D[P_choice]
    # Get rho(P) function using linear interpolation
    # lnrho = a + blnP, in simulation unit.
    func_lnrho_lnP = interpolate.splrep(np.log(tav_P), np.log(tav_rho), k=1, s=0)
    
    # Initial values, q = m(r)/M_star; x = r/R_phot.
    q_am = dic_AM_info['m_am'] / M_star
    x_am = dic_AM_info['r_am'] / R_phot
    # Independent variable in ODE is PG, direction is 
    # from matching point to surface.
    ODE_var_to_surf = (tav_P[index_3D_mp::-1]*1e+5)*G_const
    # From matching point to bottom boundary of 3D model.
    ODE_var_to_cent = (tav_P[index_3D_mp:]*1e+5)*G_const
    
    # Solve ODE to get corrected radius and enclosed mass.
    sol_to_surf = integrate.odeint(ODE_RHS, y0=[q_am, x_am],     t=ODE_var_to_surf, args=(M_star, R_phot, func_lnrho_lnP))
    sol_to_cent = integrate.odeint(ODE_RHS, y0=[q_am, x_am],     t=ODE_var_to_cent, args=(M_star, R_phot, func_lnrho_lnP))
    sol = np.concatenate( (sol_to_surf[::-1,:], sol_to_cent[1:,:]) )
    
    # Grid index.
    arr_index = np.arange(len(tav_rho))
    
    if plot:
        ym = dic_tav_3D['ym']
        # Now both ym and r are in simulatin unit
        shifted_ym = ym[index_3D_mp] - ym
        shifted_r = (sol[:,1] - sol[index_3D_mp,1])*R_phot*1e-8 
        plt.plot(arr_index, shifted_ym, 'r-', label='Original')
        plt.plot(arr_index, shifted_r, 'b:', label='Corrected')
        plt.xlabel('Index', fontsize=12, color='black')
        plt.ylabel(r'$r - r_{\rm am}$  [Mm]', fontsize=12, color='black')
        plt.legend(fontsize=12)
        plt.show()
        plt.savefig("shifted_radii.pdf")
        plt.close()
    
    return dict( {'q': sol[:,0], 'x': sol[:,1]} )


# In[ ]:




