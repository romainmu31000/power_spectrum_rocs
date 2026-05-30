import numpy as np
from scipy.optimize import curve_fit

def lorentzian(x, amp, wid, offset):
    """
    Defines a 1D Lorentzian profile.
    """
    return (amp / np.pi) * (wid / ((x)**2 + wid**2)) + offset

def fit_lorentzian_from_file(filepath):
    """
    Reads X, Y data from a .txt file, fits it to a Lorentzian profile,
    and returns the optimal parameters and their uncertainties.
    
    Parameters:
        filepath (str): The path to the .txt file.
        
    Returns:
        popt (array): Optimal values for the parameters [amp, cen, wid, offset].
        perr (array): Standard deviation (uncertainty) of the optimal parameters.
    """
    
    # 1. Load the data 
    # np.loadtxt automatically handles space, tab, or comma separation
    data = np.loadtxt(filepath,dtype=complex)
    xdata = np.real(data[:, 0])
    ydata = np.real(data[:, 1])
    
    # 2. Estimate initial parameters (p0) to help the fit converge
    offset_guess = np.min(ydata)
    amp_guess = np.max(ydata) - offset_guess
    cen_guess = xdata[np.argmax(ydata)]
    
    # Estimate width as roughly 1/10th of the x-range (heuristic)
    wid_guess = (np.max(xdata) - np.min(xdata)) / 10.0 
    
    p0 = [amp_guess, wid_guess, offset_guess]
    
    # 3. Perform the curve fit
    popt, pcov = curve_fit(lorentzian, xdata, ydata, p0=p0,)
    
    # 4. Calculate the uncertainties (1-sigma)
    # The uncertainties are the square roots of the diagonal elements of the covariance matrix
    perr = np.sqrt(np.diag(pcov))
    
    return popt, perr

# ==========================================
# Example usage:
# ==========================================
def fit(directory_path: str,i:str ):
    file = open(directory_path+'/fit.txt','w')
    for j in range(230):
        dat_path = directory_path+'/save_fft_t_u'+str(i)+'_{}.txt'.format(j)
        try:
            popt, perr = fit_lorentzian_from_file(dat_path)
            file.write('{} {} {} {} {} {} {}\n'.format(j,popt[0],popt[1],popt[2],perr[0],perr[1],perr[2]))
        except:
            file.write('{} {} {} {} {} {} {}\n'.format(0,0,0,0,0,0,0))
    file.close()