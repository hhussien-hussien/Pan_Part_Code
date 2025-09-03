def Input_data_rot():

    import math
    import numpy as np

    from types import SimpleNamespace

    class Const:
        pass

    const = Const() 

    #class MyStructure:
    #            pass



    # wing_data = MyStructure

    #> === Free Stream Properties === 
    const.alpha_deg     = 0.0                  # deg
    const.V_inf_mag     = 00.0                 # m/s 
    const.p_inf         = 1.01325*10**5         #  pascal
    const.V_lin         = [0.0, 0.0, 0.0]      # m/s
    const.omega         = [0.0, 0.0, 27.0]      # angular speed vector (rad/s)
    const.Omega         = const.omega         
    const.r_omega       = [0.00, 0.0, 0.0]    # m  angular speed point of application
    const.r_omega_p     = [0.0, 0.0, 0.0]      # position vector from point, to the origin of omega 
    const.V_rel         = [0,0,0]           # m/s
    const.naz           = 36                  
    const.dtheta_deg    = 360/const.naz        # deg
    const.dtheta_rad    = 2*math.pi/const.naz       # rad
    const.dt            = 2*math.pi/const.omega[2]/const.naz   # s  
    # const.dt            = 0.00625               # s  
    const.T_counter_tot = 2200                
    const.factor_alpha  = 1/3                  # Standard value
    const.rho_inf       = 1.225                # kg/m**3 
    const.nu_inf        = 1.460e-5             # m**2/s
    const.mach_cor      = 1                    # a Flag to use Mach number correction
    const.gamma_sos     = 1.4                 
    const.R_sos         = 286                  # m**2 / s**2 / K
    const.T_k_sos       = 273.15 + 15          # K
    const.taw_inv       = 1/const.dt           # 1/const.dt          # rad/s 
    const.conv          = 0                    # convergence condition check
    const.tolerance     = 1e-6                 # 1e-9
    const.delta         = 1.0                  # CHOOSE AN APPROPERIATE VALUE 0.2
    const.lambda1        = 0.05
    const.kernel        = 2                   
    const.omegaHD       = const.omega[2]      
    const.viscosity     = 1                    # flag to turn on the viscosity
    const.stretching    = 1                   
    const.reform        = 1                   
    const.vol_const     = 1.0                  # a tunable parameter for vol calculation
    const.vortexrad     = 1.0                  # a tunable parameter for delta_0
    const.alpha_vec     = [math.cos(math.radians(const.alpha_deg)), 0, math.sin(math.radians(const.alpha_deg))]                                       
    const.V_inf         = [const.V_inf_mag * math.cos(math.radians(const.alpha_deg)), 0, const.V_inf_mag * math.sin(math.radians(const.alpha_deg))]   
    const.u_b           = const.V_lin + np.cross(const.omega,const.r_omega_p)                                        # velocity of the body
    const.V_app         = -const.u_b + const.V_inf + const.V_rel                                                 

    const.linear_dist_1st_wake_panels = 0  # 1 for linear, 0 for constant
    const.Adam_Bash                   = 0  # 1 for using Adam-Bashforth in wake-location scheme
    const.N_wing                      = 4  # number of wings

    #########################################################################
    #> === Wings ===

    const.wing_data = []
    const.wake_data = []
    # #> === Wing1 ===
    #> === Aerofoil ===
    i = 0 
    #> Set airfoil: naca0012
    # wing data as a list

    theta_tw_vec_deg1=[0.0,0.0,0.0,0.0,-0.15,-0.95,-1.80,-2.75,-3.55,
                        -4.40,-5.30,-6.15,-7.10,-7.90,-8.80,-9.65,-10.30,-10.75,-12.30,
                        -13.10,-10.9]

    theta_tw_vec_rad1 = np.radians(theta_tw_vec_deg1) 

    nyp1 = 11 
    length1=8.16864-1.0668
    root_cutout1=1.0668*1.0
    sweep_deg1=0.0 
    sweep_rad1=np.radians(sweep_deg1)
    chord1=0.527304
    const.wing_data.append(SimpleNamespace(
        CG_pos=[7.540752, 0.0, 1.8498312],
        psi_init=np.radians(0.0),
        airfoil=SimpleNamespace(id=i, airfoil_str="NACA0012", chord=chord1, 
                                theta=np.radians(0.0),
                                xcRefPoint=0.0,refPoint=[0.0,0.0],nChordPanels=5,tw="NL",
                                theta_tw=np.radians(-16.0),
                                theta_tw_vec_deg=theta_tw_vec_deg1,theta_tw_r_R_vec=np.arange(0, 1.05, 0.05),
                                theta_tw_vec_rad=theta_tw_vec_rad1, sections=i, c0=chord1, c1=chord1, sweep_deg=sweep_deg1,
                                sweep_rad=sweep_rad1),
        span=SimpleNamespace(nyp=nyp1, length=length1, dr=length1/(nyp1 - 1), 
                            root_cutout=root_cutout1, y0=0.0+root_cutout1,y1=root_cutout1+length1),
        hinge=SimpleNamespace(hinge_axis=[chord1 * 3 / 4, 0],theta_deg = 0.0,
                            discretization='cosine', left_limit=2.825, right_limit=6.475)))
    const.wake_data.append(SimpleNamespace(nChordPanels=5, chord=5*chord1, nChordparticles=100,
                                            chordparticles=5*chord1, delta_g=1/5, delta_f=0))
                                            

    #> === Wing2 ===

    #> === Aerofoil ===
    i = 1 
    #> Set airfoil: naca0012
    # wing data as a list

    theta_tw_vec_deg1=[0.0,0.0,0.0,0.0,-0.15,-0.95,-1.80,-2.75,-3.55,
                        -4.40,-5.30,-6.15,-7.10,-7.90,-8.80,-9.65,-10.30,-10.75,-12.30,
                        -13.10,-10.9]

    theta_tw_vec_rad1 = np.radians(theta_tw_vec_deg1) 

    nyp1 = 11 
    length1=8.16864-1.0668
    root_cutout1=1.0668*1.0
    sweep_deg1=0.0 
    sweep_rad1=np.radians(sweep_deg1)
    chord1=0.527304
    const.wing_data.append(SimpleNamespace(
        CG_pos=[7.540752, 0.0, 1.8498312],
        psi_init=np.radians(90.0),
        airfoil=SimpleNamespace(id=i, airfoil_str="NACA0012", chord=chord1, 
                                theta=np.radians(0.0),
                                xcRefPoint=0.0,refPoint=[0.0,0.0],nChordPanels=5,tw="NL",
                                theta_tw=np.radians(-16.0),
                                theta_tw_vec_deg=theta_tw_vec_deg1,theta_tw_r_R_vec=np.arange(0, 1.05, 0.05),
                                theta_tw_vec_rad=theta_tw_vec_rad1, sections=i, c0=chord1, c1=chord1, sweep_deg=sweep_deg1,
                                sweep_rad=sweep_rad1),
        span=SimpleNamespace(nyp=nyp1, length=length1, dr=length1/(nyp1 - 1), 
                            root_cutout=root_cutout1, y0=0.0+root_cutout1,y1=root_cutout1+length1),
        hinge=SimpleNamespace(hinge_axis=[chord1 * 3 / 4, 0],theta_deg = 0.0,
                            discretization='cosine', left_limit=2.825, right_limit=6.475)))
    const.wake_data.append(SimpleNamespace(nChordPanels=5, chord=5*chord1, nChordparticles=100,
                                            chordparticles=5*chord1, delta_g=1/5, delta_f=0))
                                            

    #> === Wing3 ===
    i = 2  
    #> === Aerofoil === 
    #> Set airfoil: naca0012
    # wing data as a list

    theta_tw_vec_deg1=[0.0,0.0,0.0,0.0,-0.15,-0.95,-1.80,-2.75,-3.55,
                        -4.40,-5.30,-6.15,-7.10,-7.90,-8.80,-9.65,-10.30,-10.75,-12.30,
                        -13.10,-10.9]

    theta_tw_vec_rad1 = np.radians(theta_tw_vec_deg1) 

    nyp1 = 11 
    length1=8.16864-1.0668
    root_cutout1=1.0668*1.0
    sweep_deg1=0.0 
    sweep_rad1=np.radians(sweep_deg1)
    chord1=0.527304
    const.wing_data.append(SimpleNamespace(
        CG_pos=[7.540752, 0.0, 1.8498312],
        psi_init=np.radians(180.0),
        airfoil=SimpleNamespace(id=i, airfoil_str="NACA0012", chord=chord1, 
                                theta=np.radians(0.0),
                                xcRefPoint=0.0,refPoint=[0.0,0.0],nChordPanels=5,tw="NL",
                                theta_tw=np.radians(-16.0),
                                theta_tw_vec_deg=theta_tw_vec_deg1,theta_tw_r_R_vec=np.arange(0, 1.05, 0.05),
                                theta_tw_vec_rad=theta_tw_vec_rad1, sections=i, c0=chord1, c1=chord1, sweep_deg=sweep_deg1,
                                sweep_rad=sweep_rad1),
        span=SimpleNamespace(nyp=nyp1, length=length1, dr=length1/(nyp1 - 1), 
                            root_cutout=root_cutout1, y0=0.0+root_cutout1,y1=root_cutout1+length1),
        hinge=SimpleNamespace(hinge_axis=[chord1 * 3 / 4, 0],theta_deg = 0.0,
                            discretization='cosine', left_limit=2.825, right_limit=6.475)))   
    const.wake_data.append(SimpleNamespace(nChordPanels=5, chord=5*chord1, nChordparticles=100,
                                            chordparticles=5*chord1, delta_g=1/5, delta_f=0))                                    

    #> === Wing4 ===
    i = 3  
    #> === Aerofoil ===
    #> Set airfoil: naca0012
    # wing data as a list

    theta_tw_vec_deg1=[0.0,0.0,0.0,0.0,-0.15,-0.95,-1.80,-2.75,-3.55,
                        -4.40,-5.30,-6.15,-7.10,-7.90,-8.80,-9.65,-10.30,-10.75,-12.30,
                        -13.10,-10.9]

    theta_tw_vec_rad1 = np.radians(theta_tw_vec_deg1) 

    nyp1 = 11 
    length1=8.16864-1.0668
    root_cutout1=1.0668*1.0
    sweep_deg1=0.0 
    sweep_rad1=np.radians(sweep_deg1)
    chord1=0.527304
    const.wing_data.append(SimpleNamespace(
        CG_pos=[7.540752, 0.0, 1.8498312],
        psi_init=np.radians(270.0),
        airfoil=SimpleNamespace(id=i, airfoil_str="NACA0012", chord=chord1, 
                                theta=np.radians(0.0),
                                xcRefPoint=0.0,refPoint=[0.0,0.0],nChordPanels=5,tw="NL",
                                theta_tw=np.radians(-16.0),
                                theta_tw_vec_deg=theta_tw_vec_deg1,theta_tw_r_R_vec=np.arange(0, 1.05, 0.05),
                                theta_tw_vec_rad=theta_tw_vec_rad1, sections=i, c0=chord1, c1=chord1, sweep_deg=sweep_deg1,
                                sweep_rad=sweep_rad1),
        span=SimpleNamespace(nyp=nyp1, length=length1, dr=length1/(nyp1 - 1), 
                            root_cutout=root_cutout1, y0=0.0+root_cutout1,y1=root_cutout1+length1),
        hinge=SimpleNamespace(hinge_axis=[chord1 * 3 / 4, 0],theta_deg = 0.0,
                            discretization='cosine', left_limit=2.825, right_limit=6.475)))
    const.wake_data.append(SimpleNamespace(nChordPanels=5, chord=5*chord1, nChordparticles=100,
                                            chordparticles=5*chord1, delta_g=1/5, delta_f=0))
        
    #> === Wakes ===

    # i = 0  
    #> === Wake1 panel ===
    # const.wake_data(i).nChordPanels = 5                                     # trailing edge panels INCLUDED
    # const.wake_data(i).chord        = 5 * const.wing_data(i).airfoil.chord  # the wake chord
    #> === Wake1 particle ===
    # const.wake_data(i).nChordparticles = 100                                  
    # const.wake_data(i).chordparticles  = 5 * const.wing_data(i).airfoil.chord  # the wake chord

    # i = 1  
    #> === Wake2 panel ===
    # const.wake_data(i).nChordPanels = 5                                     # trailing edge panels INCLUDED
    # const.wake_data(i).chord        = 5 * const.wing_data(i).airfoil.chord  # the wake chord
    #> === Wake2 particle ===
    # const.wake_data(i).nChordparticles = 100                                  
    # const.wake_data(i).chordparticles  = 5 * const.wing_data(i).airfoil.chord  # the wake chord

    # i = 2  
    #> === Wake3 panel ===
    # const.wake_data(i).nChordPanels = 5                                     # trailing edge panels INCLUDED
    # const.wake_data(i).chord        = 5 * const.wing_data(i).airfoil.chord  # the wake chord
    #> === Wake3 particle ===
    # const.wake_data(i).nChordparticles = 100                                  
    # const.wake_data(i).chordparticles  = 5 * const.wing_data(i).airfoil.chord  # the wake chord

    # i = 3  
    #> === Wake4 panel ===
    # const.wake_data(i).nChordPanels = 5                                     # trailing edge panels INCLUDED
    # const.wake_data(i).chord        = 5 * const.wing_data(i).airfoil.chord  # the wake chord
    #> === Wake4 particle ===
    # const.wake_data(i).nChordparticles = 100                                  
    # const.wake_data(i).chordparticles  = 5 * const.wing_data(i).airfoil.chord  # the wake chord


    #> === Control Initial values ===
    # control inputs 'pitch control'
    theta_0  = math.radians(19.7) 
    theta_1s = 0.0 
    theta_1c = 0.0 
    # control inputs 'flap control'
    beta_0  = math.radians(0.0)  # -3
    beta_1s = 0.0 
    beta_1c = 0.0 

    const.u_init = [theta_0, theta_1s, theta_1c, beta_0, beta_1s, beta_1c] 
    const.pert = math.radians(2) 

    #> === delta parameters ===
    # i = 0 
    # const.wake_data(i).delta_g = 1/5 
    #const.wake_data(i).delta_f = 0.0   

    #i = 1 
    #const.wake_data(i).delta_g = 1/5 
    #const.wake_data(i).delta_f = 0.0   

    #i = 2 
    #const.wake_data(i).delta_g = 1/5 
    #const.wake_data(i).delta_f = 0.0   

    #i = 3 
    #const.wake_data(i).delta_g = 1/5 
    #const.wake_data(i).delta_f = 0.0   

    #> === Desired number of Harmonics ===
    const.NtrimHarm = 1 

    #> === Ground effect Parameters ===
    const.GE   =  1  # a flag for the ground effect 
    const.GE_z = -const.wing_data[1].span.y1  # the ground level [m] measured from the given fixed frame of reference

    print("Reading Inputs: Done!")

    return const

    # print(const.wake_data[3].nChordPanels)