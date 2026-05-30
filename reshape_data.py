import get_reynolds_tensor_x_tau_z
import move_file_to_sub
import time
import reshape_datacube
import extract_speed

t0 = time.time()
move_file_to_sub.reset_machine()
move_file_to_sub.move_2_ram('/mn/stornext/d21/RoCS/yixiaoz/stagger/sun')
reshape_datacube.reshape_datafile('sun','02',r'/dev/shm/romainmu_script')
get_reynolds_tensor_x_tau_z.get_av_reynolds_tensor_x_tau_z('sun','02',r'/dev/shm/romainmu_save/remap_datacube/ui_datacubes',True)[0,10,0]
extract_speed.u_2_ui('sun','02',r'/dev/shm/romainmu_save/remap_datacube/ui_datacubes')
print("temps de calcule totale = {}s".format((time.time()-t0)))