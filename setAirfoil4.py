def setAirfoil4(M,P,SS,c,n, x0,y0,ca,theta,mirror) :

    import math as math
    import naca4digit as naca4digit

    # percentuale di corda attorno alla quale viene ruotato il profilo
    [a,b] = naca4digit(M,P,SS,c,n)

    if ( mirror == 1 ) :
        b = -b
        a[:] = a[-2::-1] 
        b[:] = b[-2::-1]

    c1 = ca * c

    x = x0 + c1 + math.cos(theta)*(a-c1) + math.sin(theta)*b
    y = y0 - math.sin(theta)*(a-c1) + math.cos(theta)*b

    return x
    return y