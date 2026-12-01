function Q = calculate_total_heat_flux( ...
    floor_mesh_path, ...
    nquadpoints, ...
    q, ...
    boundary_segment)
% Q = calculate_total_heat_flux(floor_mesh_path, nquadpoints, q, boundary_segment)
% Total heat flux through one boundary segment (facet set):
% Inputs:  floor_mesh_path  - path to the .inp mesh file
%          nquadpoints      - quadrature points (only used for triangles)
%          q [2, nel]       - element-centre flux for every element
%          boundary_segment - facet set name, e.g. "tilesurface"
% Output:  Q [W/m]          - total heat flux per metre depth

    % Output from mesh
    [element_nodes,     ...
    node_coordinates,   ...
    ~,                  ...
    facet_sets,         ...
    ~,                  ...
    element_type        ...
    ] = read_mesh(floor_mesh_path);
    
    % [element_nr, facet_nr] 
    elements = facet_sets{boundary_segment};
    element_numbers = elements(1,:);

    % Element-centre flux [qx; qy] of the boundary elements
    q_el = q(:, elements(1,:));
    
    % Get element node numbers
    element_node_numbers = element_nodes(:, element_numbers);
    
    % Number of elements
    num_elements = size(elements, 2);
    
    % Get quadrature points
    switch element_type
        case "LinearTriangle"
            [~, points] = triangle_quadrature(nquadpoints);
        case "BilinearQuadrilateral"
            [~, points] = line_quadrature(nquadpoints); % (not used: the facet midpoint is used instead)
    end
    
    % Predefined total flux through boundary segment
    Q = 0;
    
    % Loop over all facets on the boundary segment
    for i = 1:num_elements

        % Which edge (facet) of element i lies on the boundary
        facet_nr = elements(2, i);
        
        % Weighted normal depends on element type
        switch element_type
        
            case "LinearTriangle"
                % dN/dxi is constant, so any point gives the same J
                dNdxi = linear_triangle_reference_shape_gradients(points(:,1));

                % Physical node coordinates of the boundary element
                coords = node_coordinates(:, element_node_numbers(:,i));

                J = calculate_jacobian(dNdxi, coords);

                % q_e . n_w * 2 = q_n * L: heat flux through this facet
                n_w = triangle_facet_weighted_normal(J, facet_nr);
                Q = Q + 2 * q_el(:,i)' * n_w;
            
            case "BilinearQuadrilateral"
                % Facet midpoint (xi_line = 0) in quad reference coordinates
                points_2d = quadrilateral_facet_coords(0, facet_nr);

                % J varies in a bilinear quad, so evaluate it ON the facet
                dNdxi = bilinear_quadrilateral_reference_shape_gradients(points_2d(:,1));

                % Physical node coordinates of the boundary element
                coords = node_coordinates(:, element_node_numbers(:,i));

                J = calculate_jacobian(dNdxi, coords);
                n_w = quadrilateral_facet_weighted_normal(J, facet_nr);
                
                % Same as for triangles: n_w is constant along a straight edge
                Q = Q + 2 * q_el(:,i)' * n_w;
        end
    end
end