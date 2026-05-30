import struct
import numpy as np

def write_dat(dat_path: str, mat_dat: dict):

    mat_0_0 = mat_dat[:,:,:,0,0].flatten(order='C')
    mat_0_1 = mat_dat[:,:,:,0,1].flatten(order='C')
    mat_0_2 = mat_dat[:,:,:,0,2].flatten(order='C')
    mat_1_1 = mat_dat[:,:,:,1,1].flatten(order='C')
    mat_1_2 = mat_dat[:,:,:,1,2].flatten(order='C')
    mat_2_2 = mat_dat[:,:,:,2,2].flatten(order='C')
    size_data = len(mat_0_0)
    format_str = '>' + 'f' * size_data
    # Start writing.
    f_target = open(dat_path, 'wb')
    # Big byte order!
    f_target.write(struct.pack(format_str, *mat_0_0))
    f_target.write(struct.pack(format_str, *mat_0_1))
    f_target.write(struct.pack(format_str, *mat_0_2))
    f_target.write(struct.pack(format_str, *mat_1_1))
    f_target.write(struct.pack(format_str, *mat_1_2))
    f_target.write(struct.pack(format_str, *mat_2_2))

    # Finish writing.
    f_target.close()
    
    return print("'.dat' file written in path \n", dat_path, flush=True)


# In[ ]:
