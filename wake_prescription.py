def wake_prescription(const):

    import math
    import numpy as np
    import wing_with_hinge__wake_mesh_gen_pre as wing_with_hinge__wake_mesh_gen_pre
    import wing_with_hinge__wake_mesh_gen2_hinge_partial as wing_with_hinge__wake_mesh_gen2_hinge_partial
    import TE_intersect_Func as TE_intersect_Func
    import wake_prescribe as wake_prescribe

    wing_data[1].Nb_tot           = 0 
    wake_data[1].Nw_tot           = 0 
    wake_data[1].Nw_TE_tot        = 0 
    wake_data[1].Nw_all_tot       = 0 
    wake_data[1].nT_wake_tot      = 0 
    wake_data[1].nT_wake_part_tot = 0 
    
    for i in range(const.N_wing):
        wing_data[i].nT_TE              = const.wing_data[i].span.nyp                                                             
        wing_data[i].ET_wing            = (const.wing_data[i].span.nyp - 1) * (const.wing_data[i].airfoil.nChordPanels * 2)   
        wing_data[i].nT_wing            = const.wing_data[i].span.nyp * (const.wing_data[i].airfoil.nChordPanels * 2 + 1)     
        wing_data[i].Nb                 = wing_data[i].ET_wing                                                                
        wing_data[i].wing_connect       = np.zeros(wing_data[i].ET_wing, 4)                                                      
        wing_data[i].wing_TE_L_nodes    = np.zeros(const.wing_data[i].span.nyp, 1)                                               
        wing_data[i].wing_TE_U_nodes    = np.zeros(const.wing_data[i].span.nyp, 1)                                               
        wing_data[i].wing_TE_L_panels   = np.zeros(const.wing_data[i].span.nyp - 1, 1)                                           
        wing_data[i].wing_TE_U_panels   = np.zeros(const.wing_data[i].span.nyp - 1, 1)                                           
        wing_data[i].TE_intersect_Set   = np.zeros(const.wing_data[i].span.nyp - 1, 9)                                           
        wing_data[i].wing_node_location = np.zeros(wing_data[i].ET_wing, 3)                                                       
    
        wake_data[i].Nw                     = (const.wing_data[i].span.nyp - 1) * (const.wake_data[i].nChordPanels - 1)        # without TE panels
        wake_data[i].nT_TE                  = (const.wing_data[i].span.nyp)                                                   
        wake_data[i].Nw_TE                  = const.wing_data[i].span.nyp - 1                                                  # only TE
        wake_data[i].Nw_all                 = wake_data[i].Nw_TE + wake_data[i].Nw                                             # both
        wake_data[i].ET_wake                = wake_data[i].Nw_all                                                             
        wake_data[i].nT_wake                = (const.wing_data[i].span.nyp) * (const.wake_data[i].nChordPanels + 1)            # all wake nodes including TE
        wake_data[i].Mue_wake_TE            = np.zeros(wake_data[i].Nw_TE, const.T_counter_tot)                                  
        wake_data[i].wake_connect           = np.zeros(wake_data[i].Nw_all, 4)                                                   
        wake_data[i].wake_TE_nodes          = np.zeros(const.wing_data[i].span.nyp, 1)                                             
        wake_data[i].wake_TE_panels         = np.zeros(const.wing_data[i].span.nyp - 1, 1)                                         
        wake_data[i].wake_nodes_grid        = np.zeros(const.wake_data[i].nChordPanels + 1, const.wing_data[i].span.nyp)         
        wake_data[i].wake_panels_grid       = np.zeros(const.wake_data[i].nChordPanels, const.wing_data[i].span.nyp - 1)         
        wake_data[i].wake_node_location     = np.zeros(wake_data[i].nT_wake, 3)                                                  

        wake_data[i].Nw_ghost                   = (const.wing_data[i].span.nyp - 1) * (const.wake_data[i].nChordPanels)        # without TE panels
        wake_data[i].nT_TE_ghost                = (const.wing_data[i].span.nyp)                                               
        wake_data[i].Nw_TE_ghost                = const.wing_data[i].span.nyp - 1                                              # only TE
        wake_data[i].Nw_all_ghost               = wake_data[i].Nw_TE_ghost + wake_data[i].Nw_ghost                             # both
        wake_data[i].ET_wake_ghost              = wake_data[i].Nw_all_ghost                                                   
        wake_data[i].nT_wake_ghost              = (const.wing_data[i].span.nyp) * (const.wake_data[i].nChordPanels + 1 + 1)    # all wake nodes including TE
        wake_data[i].wake_connect_ghost         = np.zeros(wake_data[i].Nw_all_ghost, 4)                                          
        wake_data[i].wake_nodes_grid_ghost      = np.zeros(const.wake_data[i].nChordPanels + 1 + 1, const.wing_data[i].span.nyp) 
        wake_data[i].wake_panels_grid_ghost     = np.zeros(const.wake_data[i].nChordPanels + 1, const.wing_data[i].span.nyp - 1) 
        wake_data[i].wake_node_location_ghost   = np.zeros(wake_data[i].nT_wake_ghost, 3)                                        

        wake_data[i].nT_wake_part               = (const.wing_data[i].span.nyp - 1) * (const.wake_data[i].nChordparticles)     # all wake particles 
        wake_data[i].wake_part_grid             = np.zeros(const.wake_data[i].nChordparticles, const.wing_data[i].span.nyp - 1)  
        wake_data[i].wake_part_location         = np.zeros(wake_data[i].nT_wake_part, 3)                                         

        wake_data[1].nT_wake_part_tot   = wake_data[1].nT_wake_part_tot + wake_data[i].nT_wake_part 
        wake_data[1].nT_wake_tot        = wake_data[1].nT_wake_tot      + wake_data[i].nT_wake      
        wing_data[1].Nb_tot             = wing_data[1].Nb_tot           + wing_data[i].Nb           
        wake_data[1].Nw_tot             = wake_data[1].Nw_tot           + wake_data[i].Nw           
        wake_data[1].Nw_TE_tot          = wake_data[1].Nw_TE_tot        + wake_data[i].Nw_TE        
        wake_data[1].Nw_all_tot         = wake_data[1].Nw_all_tot       + wake_data[i].Nw_all       

#--------------------------- PANELS GENERATION ---------------------------#
    print("Here!")
    #> === Wings ===
    for i in range(const.N_wing):
        [wing_data[i],wake_data[i]] = wing_with_hinge__wake_mesh_gen_pre(const.wing_data[i], const.wake_data[i], wing_data[i], wake_data[i]) 
        [wing_data[i].wing_node_location] = wing_with_hinge__wake_mesh_gen2_hinge_partial(const.wing_data[i], const.u_init, const.r_omega, const.wing_data[i].psi_init) 


#------------------------ TE-WING-WAKE INTERSECTIONS ---------------------#
    for i in range(const.N_wing):
        wing_data[i].TE_intersect_Set = TE_intersect_Func(wing_data[i], wake_data[i]) 

#-------------------------- WAKE PRESCRIPTION ----------------------------#
    a = 0 
    for i in range(const.N_wing):
        wake_data[i] = wake_prescribe(wake_data[i], wing_data[i], const.V_inf_mag, const.alpha_deg, const.omega, const.r_omega, const.V_lin, const.V_rel, const.dt,const.factor_alpha, const.lambda1, const.wing_data[i].span.length) 
        wake_data[1].wake_node_location_tot[a + 1 : a + wake_data[i].nT_wake * 3, 1] = np.reshape(wake_data[i].wake_node_location, wake_data[i].nT_wake * 3, []) 
        a = a + wake_data[i].nT_wake * 3 

    wake_position = wake_data[1].wake_node_location_tot 

    # figure(const.N_wing + 1)  
    # for i = 1 : const.N_wing

    #    patch('Faces', wing_data[i].wing_connect, 'Vertices', wing_data[i].wing_node_location, 'FaceColor', 'None', 'LineWidth', 1.5)
    #    grid on axis equal hold on
    #    patch('Faces', wake_data[i].wake_connect, 'Vertices', wake_data[i].wake_node_location, 'FaceColor', 'None', 'LineWidth', 1.5)
    #    grid on axis equal

    #end
    #ylim([-1 5])  xlim([-1 12]) zlim([2 4]) 
    #xlabel('x [m]')  ylabel('y [m]')  zlabel('z [m]')  
    #v = [-1 -3 2]
    #view(v) 
    #f = figure(const.N_wing + 1) 
    #f.WindowStyle = 'normal' 
    #f.WindowState = 'maximized' 
    #drawnow
    #hold off


    return wake_position