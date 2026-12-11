%% Computer Assignment 2

% Add src
addpath(genpath("src"))
addpath(genpath("assignments\CA2"))

%% Read mesh
mesh_path = "Slepner-full-model.inp";

% Output from mesh
[element_nodes,     ... % Which nodes belong to each element (connectivity)
    node_coordinates,   ... % Where each node is
    element_sets,       ... % Groups of elements (regions)
    facet_sets,         ... % Groups of edges, as element–facet pairs (boundary pieces)
    node_sets,          ... % Groups of nodes (boundary points)
    element_type        ... % Triangular or Quadrilateral 
    ] = read_mesh(mesh_path);


%% Plot mesh
% [ex, ey] = get_element_coordinates(element_nodes, node_coordinates, element_type);
% fill(ex, ey, 'w') 

%% Input data and matrix initiation

% Input data
close all
E = 30e9;           % [Pa] Elasticity module
nu = 0.2;           % Poisson's ratio
h = 65;             % [m] Depth
g = 9.81;           % [m/s2] Gravity
rho = 1000;         % [kg/m3] Water density
p = rho * g * h;    % [Pa] Pressure
b = [0;0];          % [N/m2] Body force

% Number of nodes
% Each node has 2 DOFs
ndofs = 2 * size(node_coordinates, 2);

% Initiate matrices for Ka = f
K = spalloc(ndofs, ndofs, 10*ndofs);
f = zeros(ndofs, 1);
a = zeros(ndofs, 1); 

% Number of elements
number_elements = size(element_nodes, 2);

% Assemble elasticity matrix
D = elastic_stiffness_plane_stress(E, nu);

%% Allocate K and fe to solve a
clc
nquadpoints = 2;

for i = 1:number_elements

    % Pre allocate edofs
    edofs = zeros(1,8);
    
    % Node ids
    enods = element_nodes(:,i);

    % 4 nodes, each node has 2 DOFs
    num_element_dofs = 2 * size(enods, 1);

    % Node n has 2n-1 and 2n 
    edofs_x = 2 * enods - 1;
    edofs_y = 2 * enods;

    % Assemble the edofs
    edofs(1:2:num_element_dofs) = edofs_x;
    edofs(2:2:num_element_dofs) = edofs_y;

    % Element node coordinates
    coords = node_coordinates(:, enods);  
    
    % Solve
    [Ke, fe] = bilinear_quadrilateral_elastic_element(D, b, coords, nquadpoints);

    % Add stiffness contribution to global matrix
    K(edofs, edofs) = K(edofs, edofs) + Ke;

    % Add load vector contribution to global vector
    f(edofs) = f(edofs) + fe;                   
end

%%
clc

pressure_facet = facet_sets{"PRESSURE"};

pressure_element_numbers = pressure_facet(1,:);
pressure_facet_numbers = pressure_facet(2,:);

fe_neumann = zeros(8,1)

% Loop over pressure elements
for i = 1:length(pressure_element_numbers)
    
    % Pre allocate edofs
    edofs = zeros(1,8);

    element_nr      = pressure_element_numbers(i);
    facet_nr  = pressure_facet_numbers(i);
    
    % Get node numbers for element
    enods = element_nodes(:, element_nr);
    
    % Get element DOFs
    % 4 nodes, each node has 2 DOFs
    num_element_dofs = 2 * size(enods, 1);

    % Node n has 2n-1 and 2n 
    edofs_x = 2 * enods - 1;
    edofs_y = 2 * enods;

    % Assemble the edofs
    edofs(1:2:num_element_dofs) = edofs_x;
    edofs(2:2:num_element_dofs) = edofs_y;

    % Element node coordinates
    coords = node_coordinates(:, enods);
    
    % Solve neumann condition
    fe_neumann = bilinear_quadrilateral_elastic_neumann([0;0], -p, coords, facet_nr, nquadpoints);
    
    % Add neumann attribution to the f matrix
    f(edofs) = f(edofs) + fe_neumann;

end

%% Dirichlet conditions

% Node ids on the END 1, 2, 3
enods = node_sets{"ENDS"}

cdofs = zeros(1,8);
num_element_dofs = 2 * size(enods, 1);

edofs_x = 2 * enods - 1;
edofs_y = 2 * enods;
cdofs(1:2:num_element_dofs) = edofs_x;
cdofs(2:2:num_element_dofs) = edofs_y;

% Free dofs
fdofs = setdiff(1:ndofs, cdofs);

a(cdofs) = 0;

a(fdofs) = K(fdofs, fdofs) \ 
