%% Problem 1
clc
clear all; close all;
coords = [0.0, 100.0];
P = 1e6; % N
E = 30e9; % Pa
nquadpoints = 2;

[Ke, fe] = linear_line_varying_area_bar_element(E, coords, nquadpoints);

fe(2) = fe(2) - P;

cdofs = 1;
fdofs = 2;

% Prescribed displacements
ac = 0;

% Assign displacements to matrix
a(cdofs) = ac;

% Calculate displacemnets at top
af = Ke(fdofs, fdofs) \ (fe(fdofs) - Ke(fdofs,cdofs) * ac);

% Assign
a(fdofs) = af;

fprintf("Displacement: %f mm\n", a(2) * 1000);

%% Problem 2
clc
clear all; 
close all;

% Set task to 2 or 3
task = 2;
fprintf("Answers for input, task: %d\n\n", task)

% Inputs
mesh = "reinforced_concrete.inp";
[element_nodes, ...
node_coordinates, ...
element_sets, ...
facet_sets, ...
node_sets, ...
element_type] = read_mesh(mesh);

E_concrete = 30e9; % Pa
nu_concrete = 0.22; 

E_rebar = 210e9; % Pa
nu_rebar = 0.3;

b = [0;0]; % Body load


D_concrete = elastic_stiffness_plane_strain(E_concrete, nu_concrete);
D_rebar = elastic_stiffness_plane_strain(E_rebar, nu_rebar);

% [ex, ey] = get_element_coordinates(element_nodes, node_coordinates, element_type);
% figure;
% fill(ex, ey, "w")
% axis equal;

nquadpoints = 1;

n_nodes = size(node_coordinates, 2);
n_dofs = 2 * n_nodes;

K = spalloc(n_dofs, n_dofs, 10*n_dofs);
f = zeros(n_dofs, 1);

n_elements = size(element_nodes, 2);
for i = 1:n_elements
    node_ids = element_nodes(:,i);
    coords = node_coordinates(:, node_ids);
    
    % Triangluar = 6 dofs
    e_dofs = zeros(1, 6);

    % node_id = 5
    % 2 * 5 - 1 = 9
    % 2 * 5     = 10
    x_dofs = 2 * node_ids - 1;
    y_dofs = 2 * node_ids;
    
    e_dofs(1:2:end) = x_dofs;
    e_dofs(2:2:end) = y_dofs;
    
    [Ke, fe] = linear_triangle_elastic_element(D_concrete, b, coords, nquadpoints);
    
    K(e_dofs, e_dofs) = K(e_dofs, e_dofs) + Ke;
    f(e_dofs) = f(e_dofs) + fe;
end

node_set_top = node_sets{"top"};
node_set_bottom = node_sets{"bottom"};
node_set_left = node_sets{"left"};
node_set_right = node_sets{"right"};

a = zeros(n_dofs, 1);

% Dirichlet
x1_dofs_left = 2 * node_set_left - 1;    % u = 0
x2_dofs_bottom = 2 * node_set_bottom;   % u = 0
x1_dofs_right = 2 * node_set_right - 1;  % u = 0.2 [mm]

cdofs = [x1_dofs_left; x2_dofs_bottom; x1_dofs_right];

ac_left = 0;
ac_bottom = 0;
ac_right = 0.2 / 1000; % [m]

ac = [zeros(size(x1_dofs_left, 1), 1); 
    zeros(size(x2_dofs_bottom, 1), 1);
    ac_right*ones(size(x1_dofs_right, 1), 1)];

a(cdofs) = ac;

fdofs = setdiff(1:n_dofs, cdofs);

af = K(fdofs, fdofs) \ (f(fdofs) - K(fdofs, cdofs) * ac);
a(fdofs) = af;

a_x1 = a(1:2:end);
a_x2 = a(2:2:end);

min_x1 = min(a_x1);
max_x1 = max(a_x1);

min_x2 = min(a_x2);
max_x2 = max(a_x2);

fprintf("x1: min: %.4f [mm], max: %.4f [mm]\n", min_x1 * 1000, max_x1 * 1000)
fprintf("x2: min: %.4f [mm], max: %.4f [mm]\n", min_x2 * 1000, max_x2 * 1000)