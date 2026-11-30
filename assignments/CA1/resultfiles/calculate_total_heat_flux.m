function Q = calculate_total_heat_flux( ...
    floor_mesh_path, ...
    nquadpoints, ...
    q, ...
    boundary_segment)

    % Output from mesh
    [element_nodes,     ... % Which nodes belong to each element (connectivity)
    node_coordinates,   ... % Where each node is
    element_sets,       ... % Groups of elements (regions)
    facet_sets,         ... % Groups of edges, as element–facet pairs (boundary pieces)
    node_sets,          ... % Groups of nodes (boundary points)
    element_type        ... % Triangular or Quadrilateral 
    ] = read_mesh(floor_mesh_path);
    
    % [element_nr, facet_nr] 
    elements = facet_sets{boundary_segment};
    element_numbers = elements(1,:);

    % Flux in [U;V] direction
    q_el = q(:, elements(1,:));
    
    % Get element node numbers
    element_node_numbers = element_nodes(:, element_numbers);
    
    % Number of elements
    num_elements = size(elements, 2);

    switch element_type
        case "LinearTriangle"
            [~, points] = triangle_quadrature(nquadpoints);
        case "BilinearQuadrilateral"
            [~, points] = line_quadrature(nquadpoints);
    end

    Q = 0;

    for i = 1:num_elements
        
        facet_nr = elements(2, i);

        switch element_type
        
            case "LinearTriangle"
                
                dNdxi = linear_triangle_reference_shape_gradients(points(:,1));
                coords = node_coordinates(:, element_node_numbers(:,i));
                J = calculate_jacobian(dNdxi, coords);
                n_w = triangle_facet_weighted_normal(J, facet_nr);

                Q = Q + 2 * q_el(:,i)' * n_w;
            
            case "BilinearQuadrilateral"
                points_2d = quadrilateral_facet_coords(0, facet_nr);
                dNdxi = bilinear_quadrilateral_reference_shape_gradients(points_2d(:,1));
                coords = node_coordinates(:, element_node_numbers(:,i));
                
                J = calculate_jacobian(dNdxi, coords);
                n_w = quadrilateral_facet_weighted_normal(J, facet_nr);
                
                Q = Q + 2 * q_el(:,i)' * n_w;
        end
    end
end