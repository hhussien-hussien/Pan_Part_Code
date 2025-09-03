from Input_data_rot import Input_data_rot
from wake_prescription import wake_prescription


import math
import numpy as np

# Reading the input data
const = Input_data_rot()

############################### START OF INITIALIZATION #######################################
for wing_id in range(const.N_wing):   
    if const.wake_data[wing_id].nChordparticles != 0:
        # If particles are introduced to the system, then a ghost panel row will exist
        const.wake_data[wing_id].nChordPanels = const.wake_data[wing_id].nChordPanels + 2
        # one is the ghost panel, and the other one is to store their intenisties.

#---------------------- WAKE PANEL PRESCRIPTION --------------------------#
wake_position_init = wake_prescription(const)  
wake_pos_t_count__1 = wake_position_init  

#--------------------- WAKE PARTICLE PRESCRIPTION ------------------------#
wake_position_init_part  = wake_prescription_part(const, wake_position_init)  
wake_pos_t_count__1_part = wake_position_init_part  