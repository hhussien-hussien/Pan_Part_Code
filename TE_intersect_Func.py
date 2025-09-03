function TE_intersect_Set=TE_intersect_Func(wing_data, wake_data) 

% this function generates a matrix that contains:
%[nodes of wing TE U, nodes of wing TE L, nodes of wake TE, panels of wing TE U, panels of wing TE L, panels of wake TE]
    
    TE_intersect_Set = zeros(size(wing_data.wing_TE_U_panels, 1), 9) ; 
    
    for i = 1 : size(wing_data.wing_TE_U_panels, 1)
        TE_intersect_Set(i, 7) = wing_data.wing_TE_U_panels(i, 1);
        TE_intersect_Set(i, 8) = wing_data.wing_TE_L_panels(i, 1);
        TE_intersect_Set(i, 9) = wake_data.wake_TE_panels(i, 1)  ;
    end
    
    for j = 1 : size(wing_data.wing_TE_U_panels, 1)
        TE_intersect_Set(j, 1 : 2) = [wing_data.wing_TE_U_nodes(j, 1) wing_data.wing_TE_U_nodes(j + 1, 1)];
        TE_intersect_Set(j, 3 : 4) = [wing_data.wing_TE_L_nodes(j, 1) wing_data.wing_TE_L_nodes(j + 1, 1)];
        TE_intersect_Set(j, 5 : 6) = [wake_data.wake_TE_nodes(j, 1)   wake_data.wake_TE_nodes(j + 1, 1)  ];
    end 

end
