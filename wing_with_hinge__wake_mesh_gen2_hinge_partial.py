function [wing_pos_tw_flap]=wing_with_hinge__wake_mesh_gen2_hinge_partial(flip1, const_wing_data, u_init, r_omega, psi)
%%%%%% NOTE: A correction was made to this code from the previous version
%%%%%% on line x_new(j) = XX_new(1) ; % + x_025 ; to be x_new(j) = XX_new(1) + x_025 ;
%%%%%% This is important in case the blade is not located at [0,0].

% Note: Global cartesian coordinates: x: LE->TE, z: upward 
% Note: in both connectivity matrices, nodes are in anticlock-wise 
% direction to force the normal axes to outside.

% This function is to be used when we have hinge that covers only part of the trailing edge.
% the procedure is as follows, we assume that all the wing takes the shape
% of the deflected region, and use an if-statement for the nodes outside this region to use the zero deflection case
    
    theta_psi = u_init(1) + u_init(2) * cos(psi) + u_init(3) * sin(psi) ;

    beta_psi  = u_init(4) + u_init(5) * cos(psi) + u_init(6) * sin(psi) ;

    left_limit  = const_wing_data.hinge.left_limit  ;
    right_limit = const_wing_data.hinge.right_limit ;
    def_deg     = const_wing_data.hinge.theta_deg   ;

    const_wing_data.airfoil.flip = flip1 ;

%% assuming that the defelction is through the whole trailing edge
    [rr2d_1] = build_geometry2_hinge_partial( const_wing_data.airfoil, const_wing_data.hinge, def_deg) ;
    % rr2d_1 = readmatrix("NACA0012_DUST1.xlsx");
    % this function returns the 2-D coorindates for the aerofoil data imported
   

    %> Wing
    %> Spanwise discretization
    yv = linspace( const_wing_data.span.y0, const_wing_data.span.y1, const_wing_data.span.nyp );
    
    %> Linear chord (tapering), and sweep
    cv = const_wing_data.c0 + ( yv - const_wing_data.span.y0 )/(const_wing_data.span.y1 - const_wing_data.span.y0 ) * ( const_wing_data.c1 - const_wing_data.c0 );
    if abs(const_wing_data.c1 - const_wing_data.c0) < eps
        cv = ones(size(cv)) ; % getting rid of the tapering when it is not in use
    end
    sv = yv * tan(const_wing_data.sweep_rad);

    wing_node_location = [];
    for iy = 1 : const_wing_data.span.nyp
      rrc = [ sv(iy) + cv(iy) * rr2d_1(1,:); ...
              yv(iy)*ones(1,size(rr2d_1,2)); ...
              cv(iy) * rr2d_1(2,:) ];
      % presence of cv is causing problems if there is no tapering
      wing_node_location = [ wing_node_location , rrc ];
    end
    
    wing_pos_1 = wing_node_location' + r_omega ;

%% assuming that there is no defelction through the whole trailing edge.
    [rr2d_0] = build_geometry2_hinge_partial( const_wing_data.airfoil, const_wing_data.hinge, 0.0) ;
    % rr2d_0 = readmatrix("NACA0012_DUST1.xlsx");
    % this function returns the 2-D coorindates for the aerofoil data importede
    
    %> Wing
    %> Spanwise discretization
    yv = linspace( const_wing_data.span.y0, const_wing_data.span.y1, const_wing_data.span.nyp );

    %> Linear chord (tapering), and sweep
    cv = const_wing_data.c0 + ( yv - const_wing_data.span.y0 )/(const_wing_data.span.y1 - const_wing_data.span.y0 ) * ( const_wing_data.c1 - const_wing_data.c0 );
    if abs(const_wing_data.c1 - const_wing_data.c0) < eps
        cv = ones(size(cv)) ; % getting rid of the tapering when it is not in use
    end
    sv = yv * tan(const_wing_data.sweep_rad);

    wing_node_location = [];
    for iy = 1 : const_wing_data.span.nyp
      rrc = [ sv(iy) + cv(iy) * rr2d_0(1,:); ...
              yv(iy)*ones(1,size(rr2d_0,2)); ...
              cv(iy) * rr2d_0(2,:) ];
      % presence of cv is causing problems if there is no tapering
      wing_node_location = [ wing_node_location , rrc ];
    end
    
    wing_pos_0 = wing_node_location' + r_omega ;

%% now use left and right limits
% the left and the right limits are limits on the y - position of the wing
    wing_pos = wing_pos_1 ;
    for i = 1 : size(wing_pos_1, 1)
        if wing_pos(i, 2)  < left_limit || wing_pos(i, 2) > right_limit
            
            wing_pos(i, :) = wing_pos_0(i, :) ;

        end
    end


%% Accounting for twist if exists
% 1. getting the number of y sections, and defining the vector of y 
    y_sz = const_wing_data(1).span.nyp ;
    y = yv ;

%2. creating the vector for the sectional geometrical blade angle
    if const_wing_data.airfoil.tw == "L"
    % Applying linear twist
        theta_vec(1) = theta_psi ;
        theta_vec(1 : y_sz) = theta_psi + (y(1 : end))./(y(end)) * const_wing_data(1).airfoil.theta_tw ;
    elseif const_wing_data.airfoil.tw == "NL"
    % Applying non-linear twist
    % interpolating the vector of theta_twist
        for i = 1 : y_sz
    
            r_R = (y(i))./(y(end)) ; 
    
            theta_twist(i) = interp1(const_wing_data.airfoil.theta_tw_r_R_vec, const_wing_data.airfoil.theta_tw_vec_rad, r_R) ; 
        
        end
    
        theta_vec(1 : y_sz) = theta_psi +  theta_twist ;
    end
    
    beta_vec(1 : y_sz) = beta_psi ;
    
%3. creating the sectional positions (x,z) at each blade section
    % Note: this function is to be used after creating the TE deflection
    % consequently, the coordiantes for each section are available, they are
    % just twist with the provided angle
    % for the TE defection function, the whole wing is defected with the root
    % angle, therefore each has to be deflected with its angle difference from
    % the root section.
    n_chord_node = const_wing_data(1).airfoil.nChordPanels * 2 + 1 ;
    
%4. modifying wing_pos just created with the desired twist
    wing_node_location_TE_def = wing_pos ;

    c1 = const_wing_data(1).airfoil.xcRefPoint * const_wing_data(1).airfoil.chord;

    for i = 1 : y_sz
        x_old = wing_node_location_TE_def(1 + (i-1) * n_chord_node : (i) * n_chord_node, 1) ;
        % y_old = wing_node_location_TE_def(1 + (i-1) * n_chord_node : (i) * n_chord_node, 2) ; % not to be changed
        z_old = wing_node_location_TE_def(1 + (i-1) * n_chord_node : (i) * n_chord_node, 3) ;

        % computing quarter chord of this section
        x_le = x_old((length(x_old)-1)/2+1) ; z_le = z_old((length(z_old)-1)/2+1) ;
        x_te = x_old(1) ; z_te = z_old(1) ;
        x_025 = x_le + ((x_te-x_le)/4) ;
        z_025 = z_le + ((z_te-z_le)/4) ;
        
        x_clean = x_old ; z_clean = z_old ;

        % rotating about quarter-chord
        x_new = x_clean - x_025 ; 
        z_new = z_clean - z_025 ;

        if flip1 == 1 
            % about y-z plane
            T = [ cos(-theta_vec(i)) sin(-theta_vec(i)) ; ...
                 -sin(-theta_vec(i)) cos(-theta_vec(i)) ] ;

        else

            T = [ cos(theta_vec(i)) sin(theta_vec(i)) ; ...
                 -sin(theta_vec(i)) cos(theta_vec(i)) ] ;

        end

        % T = [ cos(theta_vec(i)) sin(theta_vec(i)) ; ...
        %      -sin(theta_vec(i)) cos(theta_vec(i)) ] ;
        
        for j = 1 : length(x_new)  
            
            XX_new = T * [x_new(j);z_new(j)] ; 
            
            x_new(j) = XX_new(1) + x_025 ;

            z_new(j) = XX_new(2) + z_025 ;

        end

        wing_node_location_TE_def(1 + (i-1) * n_chord_node : (i) * n_chord_node, 1) = x_new ;
        wing_node_location_TE_def(1 + (i-1) * n_chord_node : (i) * n_chord_node, 3) = z_new ;

    end

    wing_pos_tw = wing_node_location_TE_def ;

    % If needed to flip the aerofoil 
    if flip1 == 1 
        % about y-z plane
        wing_pos_tw(:,1) = 2 * x_025 - wing_pos_tw(:,1) ;
        wing_pos_tw(:,3) = 2 * z_025 - wing_pos_tw(:,3) ;

    end

%5. modifying wing_pos just created with the desired flapping angle
    wing_node_location_TE_def = wing_pos_tw ;

    for i = 1 : y_sz
        y_old = wing_node_location_TE_def(1 + (i-1) * n_chord_node : (i) * n_chord_node, 2) ; % not to be changed
        z_old = wing_node_location_TE_def(1 + (i-1) * n_chord_node : (i) * n_chord_node, 3) ;
        
        y_new = y_old ; z_new = z_old ;

        T = [ cos(beta_vec(i)) sin(beta_vec(i)) ; ...
             -sin(beta_vec(i)) cos(beta_vec(i)) ] ;
        
        for j = 1 : length(y_new)  
            
            yz_new = T * ([y_new(j); z_new(j)] - [r_omega(2); r_omega(3)]) ; 
            
            y_new(j) = yz_new(1) + r_omega(2) ;

            z_new(j) = yz_new(2) + r_omega(3) ;

        end

        wing_node_location_TE_def(1 + (i-1) * n_chord_node : (i) * n_chord_node, 2) = y_new ;
        wing_node_location_TE_def(1 + (i-1) * n_chord_node : (i) * n_chord_node, 3) = z_new ;

    end

    wing_pos_tw_flap = wing_node_location_TE_def ;

    % Finally positioning the wing with the correct orientation of
    T = [ cos(const_wing_data.psi_init) sin(const_wing_data.psi_init) 0; ...
         -sin(const_wing_data.psi_init) cos(const_wing_data.psi_init) 0; ...
                        0                           0                 1] ;

    for n = 1 : size(wing_pos_tw_flap, 1)

        r_omega_p = wing_pos_tw_flap(n, :) - r_omega ;

        r_omega_p_T = T * r_omega_p' ;

        wing_pos_tw_flap(n, :) = r_omega_p_T' + r_omega ;

    end

end
