%% Problem 1
clc
clear all; close all;
node_coordinates = [0.0, 100.0];
P = 1e6; % N
E = 30e9; % Pa
nquadpoints = 2;

[Ke, fe] = linear_line_varying_area_bar_element(E, node_coordinates, nquadpoints);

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
task = 3;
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



nquadpoints = 1;

n_nodes = size(node_coordinates, 2);
n_dofs = 2 * n_nodes;

K = spalloc(n_dofs, n_dofs, 10*n_dofs);
f = zeros(n_dofs, 1);

n_elements = size(element_nodes, 2);
for i = 1:n_elements
    node_ids = element_nodes(:,i);
    node_coordinates = node_coordinates(:, node_ids);
    
    % Triangluar = 6 dofs
    e_dofs = zeros(1, 6);


    % node_id = 5
    % 2 * 5 - 1 = 9
    % 2 * 5     = 10
    x_dofs = 2 * node_ids - 1;
    y_dofs = 2 * node_ids;
    
    e_dofs(1:2:end) = x_dofs;
    e_dofs(2:2:end) = y_dofs;

    switch task
        case 2
            D = D_concrete;
        case 3
            if ismember(i, element_sets{"concrete"})
                D = D_concrete;
            else
                D = D_rebar;
            end
    end

    [Ke, fe] = linear_triangle_elastic_element(D, b, node_coordinates, nquadpoints);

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

x_coords_default = node_coordinates(1,:);
y_coords_default = node_coordinates(2,:);

scale_factor = 100;
node_displacements = [x_coords_default; y_coords_default];
node_displacements(1,:) = node_displacements(1,:) + a_x1' * scale_factor;
node_displacements(2,:) = node_displacements(2,:) + a_x2' * scale_factor;

[ex, ey] = get_element_coordinates(element_nodes, node_coordinates, element_type);
[Ex, Ey] = get_element_coordinates(element_nodes, node_displacements, element_type);

figure;
hold on
fill(ex, ey, "w")
fill(Ex, Ey, "r", FaceAlpha=0.3);
axis equal;
hold off

%% 
close all; clear all; clc

% inputs
k = 1.2; % W/mC

a = [0.6434, 0.4464, 1.0068, 1.1542];

x1 = [4.5671; 0.8000]; x2 = [4.8933; 0.8000];
x3 = [4.7600; 1.2000]; x4 = [4.4427; 1.2000];
node_coordinates = [x1, x2, x3, x4];

% Local coordinates for points A
xi_A = [-0.25; 0.5];

% a)
N = bilinear_quadrilateral_reference_shape_values(xi_A);
global_coords = node_coordinates * N';
x = global_coords(1,:);
y = global_coords(2,:);

fprintf("Global coordinates\n")
fprintf("x: %.2f, y: %.2f \n\n", x, y)


% b)
T_A = N * a';
fprintf("Temp in A: %.2f degC\n\n", T_A)

dNdxi = bilinear_quadrilateral_reference_shape_gradients(xi_A);
J = calculate_jacobian(dNdxi, node_coordinates);
dNdx = J' \ dNdxi;
gradT = dNdx * a';
q_A = -k * gradT

% c)
face_nr = 2;
xi_quad  = quadrilateral_facet_coords(xi_A, face_nr)
% quadrilateral_facet_weighted_normal

