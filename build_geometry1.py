
def  build_geometry1(airfoil,hinge):
    
    import math
    import numpy as np

    import naca4digit as naca4digit
    import setAirfoil4 as setAirfoil4
    import get_csi as get_csi
    # Update geometry appending new airfoils to ee,rr,ee_te arrays and incrementing nelems,npoints            
    # === Read NACA airfoil and build the geometry ===
    if airfoil.airfoil_str=='NACA' :
        # Check that the first 4 digits are 'NACA'
        print("Only NACA airfoils are implemented.")
        print("The airfoil string must begin with NACA. STOP.")
    
    if ( len(airfoil.airfoil_str) == 8 ): # NACA 4-digit airfoil
        M = int(airfoil.airfoil_str[5]  )   
        P = int(airfoil.airfoil_str[6]  ) 
        SS= int(airfoil.airfoil_str[7:8])              
    elif ( len(airfoil.airfoil_str) == 9 )  : # NACA 5-digit airfoil
        print("NACA 5-digit airfoils not implemented yet") 
    else :
        print("Only NACA 4 and 5-digit airfoils are implemented.")
        print("airfoil_str must be 8 or 9-character string")
    
    hinge_axis = hinge.hinge_axis 
    hinge_axis_x = hinge_axis[1] #[0.5]# 0.75] # hinge axes
    c = airfoil.chord # chord need to be modified if the chord changes
    n = airfoil.nChordPanels # total point
    discretization = hinge.discretization 
    theta = -np.deg2rad(hinge.theta_deg)  
    hinge_offset = 0.02
    mirror = 0 
    point_region = np.zeros(np.size(hinge_axis_x,2)+1,1)
    xv = np.zeros(1,n+1)
    delta_x = []
    delta_x_no_off = []
    
    if abs(theta) >0 :
        for i in range(len(hinge_axis_x) + 1)  :
            if i == 0 :
                delta_x[i] = hinge_axis_x[i]-0
                point_region[i] = math.floor(n*(delta_x[i]/c))     
                csi = get_csi(point_region[i], discretization)        
                xv[1:point_region[i]+1] = delta_x[i]*csi
            elif i == len(hinge_axis_x) :
                delta_x_no_off[i] = c - hinge_axis_x[i-1]
                point_region[i] = n-np.sum(point_region[range(0, i+1, 1)])
                delta_x[i] = delta_x[i-1] + delta_x_no_off[i]               
                csi = get_csi(point_region[i], discretization)
                # range1 = np.sum(point_region[range(0, i, 1)])+1:sum(point_region(1:end))+1 
                xv[np.sum(point_region[range(0,i,1)])+1:np.sum(point_region[:])+1] = \
                    csi*(delta_x[i]-delta_x[i-1])+delta_x[i-1]
            else :
                delta_x_no_off[i] = (hinge_axis_x[i] - hinge_axis_x[i-1])
                point_region[i] = np.round(n*(delta_x_no_off[i]/c))
                delta_x[i] = delta_x[i-1] + delta_x_no_off[i]
                csi = get_csi(point_region[i], discretization)
                xv[np.sum(point_region[range(0,i,1)])+1:np.sum(point_region[range(0,i+1,1)])+1] = \
                    csi*(delta_x[i]-delta_x[i-1])+delta_x[i-1]
        
        # check consistency (maybe not needed) 
        if np.sum(point_region) +1 == n+1 :
            print("everything is fine")
        else :
            print("change number of elements or rounding rule")
        
        # NACA0012 generation
        m  = M  / 100
        p  = P  / 10
        t  = SS / 100
        
        if ( m == 0 ) : # p must be .ne. 0 !!!
          p = 1 
        
        #> === Thickness ===
        # ytfcn = @(x) 5.*t.*c.*(0.2969.*(x./c).^0.5 - 0.1260.*(x./c) ...
        #    - 0.3516.*(x./c).^2 + 0.2843.*(x./c).^3 - 0.1015.*(x./c).^4)
        # 1015: open TE
        # 1036: closed TE
        yt = 5*t*c*(0.2969*(xv/c)^0.5 - 0.1260*(xv/c) \
            - 0.3516*(xv/c)^2 + 0.2843*(xv/c)^3 - 0.1015*(xv/c)^4)
        
        #> === Mean line ===
        yc = np.zeros(np.size(xv))
        
        for ii in range(n+1) :
            if xv[ii] <= p*c :
                yc[ii] = c*(m/p**2 *(xv(ii)/c) * (2*p - (xv[ii]/c)))
            else:
                yc[ii] = c*(m/(1-p)**2 * (1 + (2*p - (xv[ii]/c))*(xv[ii]/c) -2*p))
        
        #> === Mean line slope ===
        dyc = np.zeros(np.size(xv))
        
        for ii in range(n+1) :
            if xv[ii] <= p*c :
                dyc[ii] = m/p^2 * 2*(p-xv[ii]/c)
            else:
                dyc[ii] = m/(1-p)^2 * 2*(p-xv[ii]/c)
        
        #> === Upper and lower sides ===
        th = math.atan2(dyc,1)
        xU = xv - yt*math.sin(th)
        yU = yc + yt*math.cos(th)
        xL = xv + yt*math.sin(th)
        yL = yc - yt*math.cos(th)
        
        #> Sort points
        x = np.zeros(1,2*n+1)
        y = np.zeros(1,2*n+1)
        for ii in range(n) :
           x[ii] = xL(n+2-ii)
           y[ii] = yL(n+2-ii)
        
        x[range(n+1,2*n+2,1)] = xU
        y[range(n+1,2*n+2,1)] = yU
        rr = [x, y] 
    
    # hinge deflection 
        for ip in range(2*n+1) :
             d = (rr[:,ip] - hinge_axis) * [10] 
             if ( d >= hinge_offset ) :
                Rot = [ math.cos(theta), -math.sin(theta), math.sin(theta),  math.cos(theta) ] 
                rr[:,ip] = hinge_axis +  Rot * ( rr[:,ip] - hinge_axis )
             # hinge offset rounding
             elif ( d >= -hinge_offset ) :
                u  = hinge_offset
                m = - math.cos(theta)/math.sin(theta)
                yc = -m*u*(1+ math.cos(theta))+ u*math.sin(theta) #--> 1/tan(theta/2)
                thp = 0.5*(d+u)/u*theta 
                ori = [yc * math.sin(thp) - u + hinge_axis[1], yc * ( 1.-cos(thp) )]
                rr[:,ip] = [ yc * math.sin(thp) - u + hinge_axis[1] - rr[2,ip]*math.sin( thp ), \
                             yc * ( 1.-math.cos(thp) )              + rr[2,ip]*math.cos( thp )  ]
        rr[0,:] = rr[0,:] + airfoil.refPoint[0]  
        rr[1,:] = rr[1,:] + airfoil.refPoint[1]  
    else :
        [ x1 , y1 ]  = setAirfoil4(M , P , SS , \
         airfoil.chord       , airfoil.nChordPanels , \
         airfoil.refPoint[0] , airfoil.refPoint[1]  , \
         airfoil.xcRefPoint  , airfoil.theta , mirror )                        
        rr = [ [x1]  [y1] ] 

    return rr