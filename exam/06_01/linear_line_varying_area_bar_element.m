function [Ke, fe] = linear_line_varying_area_bar_element(E, coords, nquadpoints)
% [Ke, fe] = linear_line_varying_area_bar_element(E, coords, nquadpoints)
% 
% Anonymous exam code: 
% 
% Calculate the element stiffness and load vector for an elastic bar 
% element with area A(x) = A0 * (1 - 0.5 x/h), subjected to the gravity
% body load.
% Inputs
% * E: [1,1] - Young's modulus
% * coords: [1,2] - nodal coordinates of the element
% * nquadpoints: [1] - Number of quadrature points for numerical
%   integration
% Outputs
% * Ke: [2,2] - the element stiffness matrix
% * fe: [2,1] - the element load vector (due to gravity load)
% Hard-coded parameters (for convenience)

    A0 = 1.0; % m^2
    h = 100.0; % m
    rho = 2000.0; % kg/m^3
    g = 9.81; % N/kg

    Ke = zeros(2,2);
    fe = zeros(2,1);

    [weights, points] = line_quadrature(nquadpoints);
    
    for q = 1:nquadpoints
    
        xi = points(:,q);
        w = weights(q);
    
        N = linear_line_reference_shape_values(xi);
        dNdxi = linear_line_reference_shape_gradients(xi);
    
        J = calculate_jacobian(dNdxi, coords);
    
        dNdx = J' \ dNdxi;
    
        x = coords * N';
    
        A = A0 * (1 - 0.5 * x/h);
    
        Ke = Ke + dNdx' * A * E * dNdx * w * det(J);
        fe = fe - N' * A * rho * g * w * det(J);
    
    end

end
