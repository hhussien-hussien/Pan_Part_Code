def get_csi(point_reagion, discretization):

    import numpy as np
    import math as math

    csi  = [] 

    if discretization == "uniform" :
            for i1 in range(point_reagion + 1):
                csi[i1] = (np.double(i1-1)/np.double(point_reagion))            # uniform
    elif discretization == "cosine" :
            for i1 in range(point_reagion + 1):
                csi[i1] = (1.0-math.cos(math.pi*np.double(i1-1)/np.double(point_reagion)))/2  
    elif discretization == "cosineTE" :
            for i1 in range(point_reagion + 1):
                csi[i1] = math.sin(math.pi/2.*np.double(i1-1)/np.double(point_reagion));   
    elif discretization == "cosineLE" :
            for i1 in range(point_reagion + 1):
                csi[i1] = 1.0-math.cos(math.pi/2.*np.double(i1-1)/np.double(point_reagion));  

    return csi