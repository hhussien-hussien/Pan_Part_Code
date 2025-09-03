def naca4digit(M,P,SS,c,n) :
    
    import math as math
    import numpy as np

    m  = M  / 100
    p  = P  / 10
    t  = SS / 100

    if ( m == 0 ) : # p must be .ne. 0 !!!
        p = 1 
    
    #> === Chord discretization ===
    xv = np.linspace(0.0,c,n+1)            # uniform
    # xv = c/2.0 .*(1.0-cos(pi.*xv./c))   # cosine
    xv = c*(1.0-math.cos(0.5*math.pi*xv/c))   # half-cosine

    #> === Thickness ===
    # ytfcn = @(x) 5.*t.*c.*(0.2969.*(x./c).^0.5 - 0.1260.*(x./c) ...
    #    - 0.3516.*(x./c).^2 + 0.2843.*(x./c).^3 - 0.1015.*(x./c).^4)
    # 1015: open TE
    # 1036: closed TE
    yt = 5*t*c*(0.2969*(xv/c)**0.5 - 0.1260*(x/c) \
        - 0.3516*(x/c)**2 + 0.2843*(x/c)**3 - 0.1015*(x/c)**4)

    #> === Mean line ===
    yc = np.zeros(np.size(xv))

    for ii in range(n+1):
        if xv[ii] <= p*c :
            yc[ii] = c*(m/p^2 *(xv[ii]/c) * (2*p - (xv[ii]/c)))
        else :
            yc[ii] = c*(m/(1-p)^2 * (1 + (2*p - (xv[ii]/c))*(xv[ii]/c) -2*p))

    #> === Mean line slope ===
    dyc = np.zeros(np.size(xv))

    for ii in range(n+1) :
        if xv[ii] <= p*c :
            dyc[ii] = m/p**2 * 2*(p-xv[ii]/c)
        else :
            dyc[ii] = m/(1-p)**2 * 2*(p-xv[ii]/c)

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
        x[ii] = xL[n+2-ii]
        y[ii] = yL[n+2-ii]

    x[range(n+1,2*n+2,1)] = xU
    y[range(n+1,2*n+2,1)] = yU

    return x
    return y










