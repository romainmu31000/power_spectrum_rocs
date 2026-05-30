import numpy as np
import matplotlib.pyplot as plt
def plot_and_save_data(element_index=0):
    depth = np.loadtxt(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/depth.txt')
    depth = depth[:,1]
    """
    Reads data from a formatted text file, plots it, and saves the figure.
    
    Args:
        file_path (str): Path to the input text file.
        output_path (str): Path where the plot image will be saved (e.g., 'plot.png').
        element_index (int): Which element from the first list to use for the Y-axis (0, 1, or 2).
    """
    x_data = []
    y_data = []
    plt.figure()
    y_data = np.loadtxt(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/lorentz fit/ux_fit/fit.txt')
    plt.plot(depth, y_data[:,element_index+1],label='x')
    y_data = np.loadtxt(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/lorentz fit/uz_fit/fit.txt')
    plt.plot(depth, y_data[:,element_index+1],label='z')
    
    # Formatting the plot
    elem = ['A','Gamma','C']
    plt.title('{} value of the lorentzian fit'.format(elem[element_index]))
    plt.xlabel('Depth (Mm)')
    plt.ylabel('{}'.format(elem[element_index]))
    plt.legend()
    plt.savefig('lorentzian_{}.pdf'.format(elem[element_index]))
    print(f"Plot successfully saved to:")
    
    # Close the plot to free memory
    plt.close()
    
def plot_error(element_index=0):
    depth = np.loadtxt(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/depth.txt')
    depth = depth[:,1]
    """
    Reads data from a formatted text file, plots it, and saves the figure.
    
    Args:
        file_path (str): Path to the input text file.
        output_path (str): Path where the plot image will be saved (e.g., 'plot.png').
        element_index (int): Which element from the first list to use for the Y-axis (0, 1, or 2).
    """
    x_data = []
    y_data = []
    plt.figure()
    y_data = np.loadtxt(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/lorentz fit/ux_fit/fit.txt')
    plt.plot(depth, y_data[:,element_index+4],label='x')
    y_data = np.loadtxt(r'/mn/stornext/u3/romainmu/pc/Desktop/python_stagger/code_folder_test/folder uselful code BUGGED NOT TO BE PUSHED/save_file/lorentz fit/uz_fit/fit.txt')
    plt.plot(depth, y_data[:,element_index+4],label='z')
    
    # Formatting the plot
    elem = ['A','Gamma','C']
    plt.title('{} value of the lorentzian fit incertitude'.format(elem[element_index]))
    plt.xlabel('Depth (Mm)')
    plt.ylabel('incertitude on {}'.format(elem[element_index]))
    plt.legend()
    plt.savefig('lorentzian_{}_error.pdf'.format(elem[element_index]))
    print(f"Plot successfully saved to:")
    
    # Close the plot to free memory
    plt.close()