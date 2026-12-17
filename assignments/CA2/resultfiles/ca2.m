%% Computer Assignment 2
% VSM167 - Finite Element Methods - Basics
% Arvid Sigurdsson & Linda Matsuhashi
% ===================================================
clc
close all
% Read mesh
mesh_path = "Slepner-full-model.inp";

% Output from mesh
[element_nodes,         ... % Which nodes belong to each element (connectivity)
    node_coordinates,   ... % Where each node is
    element_sets,       ... % Groups of elements (regions)
    facet_sets,         ... % Groups of edges, as element–facet pairs (boundary pieces)
    node_sets,          ... % Groups of nodes (boundary points)
    element_type        ... % Element type (Bilinear Quadrilateral)
    ] = read_mesh(mesh_path);

% Input data
close all
E = 30e9;           % [Pa] Youngs modulus
nu = 0.2;           % Poisson's ratio
h = 65;             % [m] Water depth
g = 9.81;           % [m/s2] Gravity
rho = 1000;         % [kg/m3] Water density
p = rho * g * h;    % [Pa] Water pressure
b = [0;0];          % [N/m3] Body force - gravity acts out of plane

% Number of DOFs
% Each node has 2 DOFs, u is a vector with displacements
% in x and y direction
ndofs = 2 * size(node_coordinates, 2);

% Initiate stiffness matrix, load vector and displacement vector a for Ka = f
K = spalloc(ndofs, ndofs, 10*ndofs);
f = zeros(ndofs, 1);
a = zeros(ndofs, 1); 

% Number of elements
number_elements = size(element_nodes, 2);

% Plane stress constitutive matrix
D = elastic_stiffness_plane_stress(E, nu);

%% Assemble global K and f to solve a

% 2x2 Gauss points per element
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
    
    % Compute stiffness and load vector
    [Ke, fe] = bilinear_quadrilateral_elastic_element(D, b, coords, nquadpoints);

    % Add stiffness contribution to global matrix
    K(edofs, edofs) = K(edofs, edofs) + Ke;

    % Add load vector contribution to global vector
    f(edofs) = f(edofs) + fe;                   
end

%% Neumann BC, water pressure on the inner faces

% Get pressure facets
pressure_facet = facet_sets{"PRESSURE"};
pressure_element_numbers = pressure_facet(1,:);
pressure_facet_numbers = pressure_facet(2,:);

% Pre allocate zeros into a vector for inserting calculated neumann contributions
fe_neumann = zeros(8,1);

% Loop over pressure elements
for i = 1:length(pressure_element_numbers)
    
    % Pre allocate edofs
    edofs = zeros(1,8);
    
    % Get element and facet number for element
    element_nr = pressure_element_numbers(i);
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
    
    % Compute element load vector from the pressure
    % t  = [0;0] : no load in a fixed x/y direction
    % tn = -p    : normal traction: total traction t_total = -p*n
    %              (n points out of the concrete, water pushes inward)
    fe_neumann = bilinear_quadrilateral_elastic_neumann([0;0], -p, coords, facet_nr, nquadpoints);
    
    % Add neumann contribution to the global load vector f
    f(edofs) = f(edofs) + fe_neumann;

end


%% Dirichlet conditions & solving a

% Node ids on the END 1, 2, 3
enods = node_sets{"ENDS"};

% Number of constrained DOFs
num_element_dofs = 2 * size(enods, 1);

edofs_x = 2 * enods - 1;
edofs_y = 2 * enods;
cdofs(1:2:num_element_dofs) = edofs_x;
cdofs(2:2:num_element_dofs) = edofs_y;

% Free DOFs
fdofs = setdiff(1:ndofs, cdofs);

% Prescribed Dirichlet BC
% Clamped boundaries for the ends (u_x = u_y = 0)
% Each condition is one fixed DOF
ac = 0;
a(cdofs) = ac;

% Solve a for free DOFs
a(fdofs) = K(fdofs, fdofs) \ (f(fdofs) - K(fdofs, cdofs) * a(cdofs));

% Reaction forces in the ends, equilibrium check gives approx zero.
sets = ["END1", "END2", "END3"];
fx = zeros(1,3);
fy = zeros(1,3);

for i = 1:length(sets)
    set_i = sets(i);
    rnodes = node_sets{set_i};
    rxdofs = 2 * rnodes - 1;
    rydofs = 2 * rnodes;

    fx(i) = sum(K(rxdofs,:) * a - f(rxdofs));
    fy(i) = sum(K(rydofs,:) * a - f(rydofs));

    fprintf("Reaction force in x -direction at %s: %.1f kN/m\n", set_i, fx(i)/1e3)
    fprintf("Reaction force in y -direction at %s: %.1f kN/m\n\n", set_i, fy(i)/1e3)
end

F_x = sum(fx);
F_y = sum(fy);

fprintf("Equilibrium check:\nF_x = %.3e N/m\nF_y = %.3e N/m\n\n", F_x, F_y)



%% Calculate VON MISES

svm_el = zeros(number_elements, 1);

for i = 1:number_elements
    
    % Element node numbers for element i
    enods = element_nodes(:, i);
    
    % 2 DOFs per node
    num_element_dofs = 2 * size(enods, 1);
    
    % Allocate DOFs [x, y, x, y .....]
    edofs_x = 2 * enods - 1;
    edofs_y = 2 * enods;
    edofs(1:2:num_element_dofs) = edofs_x;
    edofs(2:2:num_element_dofs) = edofs_y;
    
    % Node coordinates
    coords = node_coordinates(:,enods);
    
    % Calculate the stresses for the quadrature points
    sig_qp = bilinear_quadrilateral_elastic_stress(D, coords, a(edofs), nquadpoints);
    
    sig_qp_vonmises = zeros(1, size(sig_qp, 2));
    for n = 1:size(sig_qp, 2);
        % Calculate the von Mises stress given the stress sigma in Voigt notation
        sig_qp_vonmises(n) = vonmises(sig_qp(:, n));
    end
    
    % Compute mean over the 4 Gauss points
    sig_mean = mean(sig_qp_vonmises);
    svm_el(i) = sig_mean;
end

% Find element with max vM stress
fprintf("Max von Mises stress: %.2f MPa\n", max(svm_el)/1e6)
[~, k] = max(svm_el, [], "All");
fprintf("Max stress occurs in element: %d\n", k)
enods = element_nodes(:,k);
coords = node_coordinates(:, enods);
x_ = mean(coords(1,:));
y_ = mean(coords(2,:));
fprintf("Element central coordinate: [%.2f , %.2f]\n", x_, y_)



%% Plotting
% close all
% Mesh
[ex, ey] = get_element_coordinates(element_nodes, node_coordinates, element_type);
figure
fill(ex, ey, "w")
title("Model mesh from abaqus")
xlabel("x [m]")
ylabel("y [m]")

% vM stresses
figure
hold on
fill(ex, ey, svm_el / 1e6, EdgeColor="none")
cb = colorbar;
cb.Label.String = "\sigma_{vM} [MPa]";
title("Von Mises stresses in each element [MPa]")
xlabel("x [m]")
ylabel("y [m]")
hold off

%% Results
fprintf("\nNumber of nodes: %d\n", size(node_coordinates, 2))
fprintf("Number of elements: %d\n", number_elements)
fprintf("2x2 Gauss points\n")
fprintf("Clamped ends\n")
ux = a(1:2:end);
uy = a(2:2:end);
u_ = sqrt(ux.^2 + uy.^2);
fprintf("Max displacement: %.2f mm\n", max(u_) * 1000)

