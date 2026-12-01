% VSM167
% Computer Assignment 1
% Written by: Arvid & Linda

% Add src
addpath(genpath("src"))
addpath(genpath("assignments\CA1"))

%% Solve FE problem and plot temperature distribution
clc
close all 

% Input parameters
r = 0.1;    % [m] Heat source radius
T_room = 20; % [C] Room temperature
T_out = -10; % [C] Outside temperature
Q_h = 200; % [W/m] Heat source
q_2 = - Q_h / (2*r*pi); % [W/m2] Heat flux in q_2

% Heat conductivity
k_floor_tiles       = 1.0; % [W/mC]
k_floor_structure   = 2.0; % [W/mC]
k_wall_structure    = 0.1; % [W/mC]

% Heat model
floormesh_tria_path = fullfile("assignments", "CA1", "inputdata", "floormesh_tria.inp");
floormesh_quad_path = fullfile("assignments", "CA1", "inputdata", "floormesh_quad.inp");

% Input path
floormesh_path = floormesh_quad_path;

% Output from mesh
[element_nodes,     ... % Which nodes belong to each element (connectivity)
node_coordinates,   ... % Where each node is
element_sets,       ... % Groups of elements (regions)
facet_sets,         ... % Groups of edges, as element–facet pairs (boundary pieces)
node_sets,          ... % Groups of nodes (boundary points)
element_type        ... % Triangular or Quadrilateral 
] = read_mesh(floormesh_path);

% Set amount of quadrilateral points
switch element_type
    case "LinearTriangle"
        nquadpoints = 1;
    case "BilinearQuadrilateral"
        nquadpoints = 2;
end

% Number of DOFs 
ndofs = size(node_coordinates, 2);

% Initiate matrices for Ka = f
K = spalloc(ndofs, ndofs, 10*ndofs);
f = zeros(ndofs, 1);
a = zeros(ndofs, 1); 

% Number of elements
number_elements = size(element_nodes, 2); 

% Allocate heat conductivity for each element where conductivity are given
k_el = zeros(number_elements, 1);
k_el(element_sets{"tiles"}) = k_floor_tiles;
k_el(element_sets{"floorstructure"}) = k_floor_structure;
k_el(element_sets{"wallstructure"}) = k_wall_structure;

% Create K and f matrix to solve a
for i = 1:number_elements

    element_node_ids = element_nodes(:, i);          % Element node ids
    coords = node_coordinates(:, element_node_ids);  % Element node coordinates

    % Conductivity matrix
    k = k_el(i);
    if k == 0
        error("conductivity cant be zero")
    end
    D = k * eye(2);
    
    % Solving Ke and fe
    switch element_type
        case "LinearTriangle"
            [Ke, fe] = linear_triangle_heat_element(D, 0, coords, nquadpoints);
        case "BilinearQuadrilateral"
            [Ke, fe] = bilinear_quadrilateral_heat_element(D, 0, coords, nquadpoints);
        otherwise
            error("Unknown element type")
    end

    edofs = element_node_ids;                   
    K(edofs, edofs) = K(edofs, edofs) + Ke;     % Add stiffness contribution to global matrix
    f(edofs) = f(edofs) + fe;                   % Add load vector contribution to global vector
end

% Set roomside DOFs
% Make the tile and wall surface to union in order to not duplicate corner DOFs
dofs_roomside = union(node_sets{"tilesurface"}, node_sets{"wallsurface"});

% Set outside DOFs
dofs_outside = node_sets{"outsurface"};

% Dirichlet boundaries
constrained_dofs = union(dofs_roomside, dofs_outside);

% Allocate the given temperatures
a(dofs_roomside) = T_room;
a(dofs_outside)  = T_out;

% Extract facets where the flux source is located
hole_facets = facet_sets{"hole"};

% Create f matrix for inserting neumann contribution
f_neumann = zeros(ndofs, 1);

% Solve neumann contributions, loop through each element
for i = 1:size(hole_facets, 2)
    
    element_nr = hole_facets(1, i);
    facet_nr = hole_facets(2, i);

    enods = element_nodes(:, element_nr);
    coords = node_coordinates(:, enods);
    
    % Solve neumann
    switch element_type
        case "LinearTriangle"
            f_neumann(enods) = f_neumann(enods) + linear_triangle_heat_neumann(q_2, coords, facet_nr, nquadpoints);
        case "BilinearQuadrilateral"
            f_neumann(enods) = f_neumann(enods) + bilinear_quadrilateral_heat_neumann(q_2, coords, facet_nr, nquadpoints);
        otherwise
            error("Unknown element type")
    end


end

% Add flux to the neumann DOFs
f = f + f_neumann;            

% The rest are unknown -> free to change
fdofs = setdiff(1:ndofs, constrained_dofs);    

% Solve for the unknown DOFs: af = Kff^{-1} * (ff - Kfc * ac)
af = K(fdofs, fdofs) \ (f(fdofs) - K(fdofs, constrained_dofs) * a(constrained_dofs));

% Allocate the solved temperatures into the a matrix
a(fdofs) = af;

%% PLOT TEMPERATURE DISTRUBUTION
switch element_type
    case "LinearTriangle"
        title_ = "Triangular Mesh";
    case "BilinearQuadrilateral"
        title_ = "Quadrilateral mesh";
end
figure
ae = get_element_dofs(element_nodes, a, 1);
[ex, ey] = get_element_coordinates(element_nodes, node_coordinates, element_type);
fill(ex, ey, ae);
title("Temperature Distribution: " + title_)
xlabel("w [m]")
ylabel("h [m]")
axis equal;
colorbar
%%  calculate and plot heat flux in the center of each element

% Heat flux matrix
q = zeros(2, number_elements);

% Calculate center flux for each element
for i = 1:number_elements

    element_node_ids = element_nodes(:, i);          % Element node ids
    coords = node_coordinates(:, element_node_ids);  % Element node coordinates
    
    % Conductivity matrix
    k = k_el(i);
    if k == 0
        error("conductivity cant be zero")
    end
    D = k * eye(2);
    
    switch element_type
        case "LinearTriangle"
            q(:,i) = linear_triangle_heat_flux(D, coords, ae(:,i), 1);
        case "BilinearQuadrilateral"
            q(:,i) = bilinear_quadrilateral_heat_flux(D, coords, ae(:,i), 1);
        otherwise
            error("Unknown element type")
    end
end

%% PLOT FLUX IN EACH ELEMENT
[ex, ey] = get_element_coordinates(element_nodes, node_coordinates, element_type);

% Vector anchor coordinates
X = mean(ex);
Y = mean(ey);

% Vector scalars
U = q(1,:);
V = q(2,:);

% Plot
figure
hold on
fill(ex, ey, 'w', 'EdgeAlpha', 0.3);
quiver(X, Y, U, V, 'r')
title("Heat Flux: " + title_)
xlabel("w [m]")
ylabel("h [m]")
axis equal
hold off

%% Calculate the total heat flux for boundary segment 3,4 & 6
% See function @calculate_total_heat_flux

Q_tilesurface = calculate_total_heat_flux( ...
floormesh_path, ...
nquadpoints, ...
q, ...
"tilesurface");

Q_wallsurface = calculate_total_heat_flux( ...
floormesh_path, ...
nquadpoints, ...
q, ...
"wallsurface");

Q_outsurface = calculate_total_heat_flux( ...
floormesh_path, ...
nquadpoints, ...
q, ...
"outsurface");

fprintf("Total heat flux through the floor tiles: %.3f W/m\n", Q_tilesurface)
fprintf("Total heat flux from the room into the wall: %.3f W/m\n", Q_wallsurface)
fprintf("Total heat flux from the wall out into the outsurface: %.3f W/m\n", Q_outsurface)




