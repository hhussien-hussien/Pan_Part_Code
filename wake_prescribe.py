function wake_data = wake_prescribe(wake_data, wing_data, V_inf_mag, alpha_deg, omega, r_omega, V_lin, V_rel, dt, factor_alpha, lambda, span)
% To speed up the convergence of the solution, the wake panels are to be prescribed.
% this function is used to prescribe the wake panels, in order to save the
% time for its evolution.
    
    V_inf = V_inf_mag * [cosd(alpha_deg), 0, sind(alpha_deg)] ;
    tangl_wake_TE = zeros(size(wake_data.wake_nodes_grid, 2), 3) ;

    for j = 1 : size(wake_data.wake_panels_grid, 2)

        tangl_U_wing_TE = (wing_data.wing_node_location(wing_data.wing_connect(wing_data.TE_intersect_Set(j, 7), 2),:) - wing_data.wing_node_location(wing_data.wing_connect(wing_data.TE_intersect_Set(j, 7), 1), :)) * 0.5  ;
        tangl_U_wing_TE = tangl_U_wing_TE / norm(tangl_U_wing_TE) ;
        tangl_L_wing_TE = (wing_data.wing_node_location(wing_data.wing_connect(wing_data.TE_intersect_Set(j, 8), 1),:) - wing_data.wing_node_location(wing_data.wing_connect(wing_data.TE_intersect_Set(j, 8), 2), :)) * 0.5  ;
        tangl_L_wing_TE = tangl_L_wing_TE / norm(tangl_L_wing_TE) ;
        tangl_wake_TE(j, :) = ((tangl_U_wing_TE+tangl_L_wing_TE)) / norm((tangl_U_wing_TE + tangl_L_wing_TE)) ;
    
    end
    
    for j = 1 : size(wake_data.wake_panels_grid, 2) % coln % first nodes' row

        wake_data.wake_node_location(wing_data.TE_intersect_Set(j, 5), :) = ...
            (wing_data.wing_node_location(wing_data.TE_intersect_Set(j, 1), :) + ...
                wing_data.wing_node_location(wing_data.TE_intersect_Set(j, 3), :)) /2 ; 

        wake_data.wake_node_location(wing_data.TE_intersect_Set(j, 6), :) = ...
            (wing_data.wing_node_location(wing_data.TE_intersect_Set(j, 2), :) + ...
                wing_data.wing_node_location(wing_data.TE_intersect_Set(j, 4), :)) /2 ; 
                  
    end
    
    for i = 1 : size(wake_data.wake_nodes_grid, 2) % coln

        for j = 1 : size(wing_data.TE_intersect_Set, 1)

            if (wake_data.wake_nodes_grid(1, i) == wing_data.TE_intersect_Set(j, 5))||(wake_data.wake_nodes_grid(1, i) == wing_data.TE_intersect_Set(j, 6))
            
                tangl = tangl_wake_TE(j, :) ;
                break ;
            
            end

        end

        for j = 1 : 1 % row % first panels % second nodes' row

            dtheta = omega(3) * dt ; % rad
            
            T = [ cos(dtheta) sin(dtheta) 0; ...
                 -sin(dtheta) cos(dtheta) 0; ...
                        0           0     1] ;

            r_omega_p = wake_data.wake_node_location(wake_data.wake_nodes_grid(j, i), :) - r_omega ;

            V_app = - (V_lin) + V_inf + V_rel ; 

            Rot = (transpose(T * r_omega_p') + r_omega) ;

            V_rot = (Rot - wake_data.wake_node_location(wake_data.wake_nodes_grid(j, i), :)) / dt ;

            wake_data.wake_node_location(wake_data.wake_nodes_grid(j + 1, i), :) = ...
                wake_data.wake_node_location(wake_data.wake_nodes_grid(j, i), :)...
                  + (norm(V_app + V_rot) * tangl * factor_alpha * dt) ;
            
        end

        for j = 2 : size(wake_data.wake_nodes_grid,1)-1 % after second nodes' row

            r_omega_p = wake_data.wake_node_location(wake_data.wake_nodes_grid(j, i), :) - r_omega ;

            dtheta =  omega(3) * dt ; % rad
            
            T = [ cos(dtheta) sin(dtheta) 0; ...
                 -sin(dtheta) cos(dtheta) 0; ...
                        0           0     1] ;
            
            V_app     = - (V_lin) + V_inf + V_rel ; 

            wake_data.wake_node_location(wake_data.wake_nodes_grid(j + 1, i), :) = ...
                0.0 * wake_data.wake_node_location(wake_data.wake_nodes_grid(j , i), :)...
                  + V_app * dt + (transpose(T * r_omega_p') + r_omega) ...
                  - [0,0,lambda] * (omega(3) * span) * dt ;
        end

    end

end