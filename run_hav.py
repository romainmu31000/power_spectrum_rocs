#!/usr/bin/env ipython

import sys
import write_hav_multi_ss_Lv6, glo_para_Lv0

glo_para_Lv0.glo_para()

grid_name = sys.argv[1]
vmod = sys.argv[2]
num_ss = int(sys.argv[3])
# Path where the simulation snapshots are stored
glo_para_Lv0.DIRPATH = sys.argv[4]
nc = int(sys.argv[5])

# Add optional output 
lst_opt_out= list(['cs'])
write_hdf5 = True

write_hav_multi_ss_Lv6.write_hav_multi_ss(grid_name=grid_name, vmod=vmod, \
num_ss=num_ss, lst_opt_out=lst_opt_out, nc=nc, write_hdf5=write_hdf5)
