def  wing_with_hinge__wake_mesh_gen_pre(const_wing_data, const_wake_data, wing_data, wake_data):

    import math as math
    import numpy as np
    import build_geometry1 as build_geometry1
    import wake_gen as wake_gen
# Note: Global cartesian coordinates: x: LE->TE, z: upward 
# Note: in both connectivity matrices, nodes are in anticlock-wise 
# direction to force the normal axes to outside.

    [rr2d] = build_geometry1( const_wing_data.airfoil, const_wing_data.hinge) 
    # rr2d = readmatrix("NACA0012_DUST1.xlsx")
    # this function returns the 2-D coorindates for the aerofoil data imported

    print("Hi!!")

    # now we generate the wake_data panels 
    [rr2d_wake] = wake_gen(rr2d, const_wake_data.chord, const_wake_data.nChordPanels) 

    ##
    #> Wing
    #> Spanwise discretization
    yv = np.linspace( const_wing_data.span.y0, const_wing_data.span.y1, const_wing_data.span.nyp )
    
    #> Linear chord (tapering), and sweep
    cv = const_wing_data.c0 + ( yv - const_wing_data.span.y0 )/(const_wing_data.span.y1 - const_wing_data.span.y0 ) * ( const_wing_data.c1 - const_wing_data.c0 )
    if abs(const_wing_data.c1 - const_wing_data.c0) < 10**(-6) :
        cv = np.ones(np.size(cv))  # getting rid of the tapering when it is not in use

    sv = yv * math.tan(const_wing_data.sweep_rad)

    wing_node_location = []

    for iy in range(const_wing_data.span.nyp) :
        rrc = [sv[iy]+ cv[iy]*rr2d[1,:],  yv[iy]*np.ones(1,np.size(rr2d,2)), cv[iy] * rr2d[2,:] ]
        # presence of cv is causing problems if there is no tapering
        wing_node_location = [ wing_node_location , rrc ]
    
    wake_node_location = []
    for iy in range(const_wing_data.span.nyp) : 
      rrc_wake = [ sv[iy] + cv[iy] * rr2d_wake[1,:], \
              yv[iy]*np.ones(1,np.size(rr2d_wake,2)), \
              cv[iy] * rr2d_wake[2,:] ]
      wake_node_location = [ wake_node_location , rrc_wake ]

    
    #> Number of points
    # np1 = np.size(wing_node_location,2)
    
    #> Build connectivity for the wing to patch plot
    nel_c = const_wing_data.airfoil.nChordPanels
    nel_s = const_wing_data.span.nyp-1
    nel   = 2 * nel_c * nel_s
    wing_connect = np.zeros(4, nel)

    for iss in range(const_wing_data.span.nyp - 1) :
        wing_connect[1, 1 + (iss - 1) * 2 * nel_c : iss * 2 * nel_c] = range(1 + (iss - 1) * (2 * nel_c + 1),iss       * (2 * nel_c + 1),1) 
        wing_connect[2, 1 + (iss - 1) * 2 * nel_c : iss * 2 * nel_c] = range(2 + (iss - 1) * (2 * nel_c + 1),iss       * (2 * nel_c + 2),1)
        wing_connect[3, 1 + (iss - 1) * 2 * nel_c : iss * 2 * nel_c] = range(2 + (iss    ) * (2 * nel_c + 1),iss       * (2 * nel_c + 2),1)
        wing_connect[4, 1 + (iss - 1) * 2 * nel_c : iss * 2 * nel_c] = range(1 + (iss    ) * (2 * nel_c + 1),iss       * (2 * nel_c + 1),1)

    
    #> Build connectivity for the wake_data to patch plot
    nel_c_wake = const_wake_data.nChordPanels / 2 
    nel_s = const_wing_data.span.nyp - 1
    nel_wake   = 2 * nel_c_wake * nel_s 
    wake_connect = np.zeros(4, nel_wake)

    for iss in range(const_wing_data.span.nyp) :
        wake_connect(1, 1 + (iss - 1) * 2 *nel_c_wake : iss * 2 * nel_c_wake) = 1 + (iss - 1) * (2 * nel_c_wake + 1) : iss       * (2 * nel_c_wake + 1) - 1
        wake_connect(2, 1 + (iss - 1) * 2 *nel_c_wake : iss * 2 * nel_c_wake) = 2 + (iss - 1) * (2 * nel_c_wake + 1) : iss       * (2 * nel_c_wake + 1)    
        wake_connect(3, 1 + (iss - 1) * 2 *nel_c_wake : iss * 2 * nel_c_wake) = 2 + (iss  )   * (2 * nel_c_wake + 1) : (iss + 1) * (2 * nel_c_wake + 1)    
        wake_connect(4, 1 + (iss - 1) * 2 *nel_c_wake : iss * 2 * nel_c_wake) = 1 + (iss  )   * (2 * nel_c_wake + 1) : (iss + 1) * (2 * nel_c_wake + 1) - 1

    
    # Final step in the mesh is to derive the other important data that will be
    # used during the solution
    # Wing TE U panels, Wing TE L panels, wake_data TE panels
    wing_data.wing_TE_L_panels(1, 1) = 1 
    wing_data.wing_TE_U_panels(1, 1) = (const_wing_data.airfoil.nChordPanels) * 2 
    
    for i = 2 : (const_wing_data.span.nyp - 1)
        wing_data.wing_TE_L_panels(i, 1) = wing_data.wing_TE_L_panels(i - 1, 1) + (const_wing_data.airfoil.nChordPanels) * 2 
        wing_data.wing_TE_U_panels(i, 1) = wing_data.wing_TE_U_panels(i - 1, 1) + (const_wing_data.airfoil.nChordPanels) * 2 
    end
    
    wing_data.wing_TE_L_nodes(1, 1) = 1 
    wing_data.wing_TE_U_nodes(1, 1) = (const_wing_data.airfoil.nChordPanels) * 2 + 1  
    for i = 2 : (const_wing_data.span.nyp)
        wing_data.wing_TE_L_nodes(i, 1) = wing_data.wing_TE_L_nodes(i - 1, 1) + (const_wing_data.airfoil.nChordPanels) * 2 + 1 
        wing_data.wing_TE_U_nodes(i, 1) = wing_data.wing_TE_U_nodes(i - 1, 1) + (const_wing_data.airfoil.nChordPanels) * 2 + 1 
    end
    
    wake_data.wake_TE_panels(1, 1) = 1 
    for i = 2 : (const_wing_data.span.nyp - 1)
        wake_data.wake_TE_panels(i, 1) = wake_data.wake_TE_panels(i - 1, 1) + const_wake_data.nChordPanels 
    end
    
    wake_data.wake_TE_nodes(1,1) = 1 
    for i = 2 : (const_wing_data.span.nyp)
        wake_data.wake_TE_nodes(i,1) = wake_data.wake_TE_nodes(i - 1, 1) + const_wake_data.nChordPanels + 1 
 
    k = 1 
    for j = 1 : const_wing_data.span.nyp - 1 # coln
        for i = 1 : const_wake_data.nChordPanels # row
            wake_data.wake_panels_grid(i, j) = k 
            k = k + 1 

    
    k = 1 
    for j = 1 : const_wing_data.span.nyp # coln
        for i = 1 : const_wake_data.nChordPanels + 1 # row
            wake_data.wake_nodes_grid(i, j) = k 
            k = k + 1 

    # 1. we need to flip the main four matrices, because that is how they are used in the main function.
    wing_data.wing_connect       = np.transpose(wing_connect)       
    wake_data.wake_connect       = np.transpose(wake_connect)       

    return [wing_data]
    return [wake_data]
