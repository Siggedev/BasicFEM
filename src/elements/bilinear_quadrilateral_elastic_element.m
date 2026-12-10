function [Ke, fe] = bilinear_quadrilateral_elastic_element(D, b, coords, nquadpoints)
% [Ke, fe] = bilinear_quadrilateral_elastic_element(D, b, coords, nquadpoints)
% Calculate the element stiffness and load vector for linear elasticity
% on a bilinear quadrilateral element, with constant stiffness, `D`, and 
% constant body force (per area), `b`. Use `nquadpoints` in each direction
% to perform the numerical quadrature.
% Inputs
% * D: [3,3] - elasticity tensor following Hooke's law
% * b: [2,1] - body load (per area)
% * coords: [2,4] - nodal coordinates of the element
% * nquadpoints: [1] - Number of quadrature points in each direction for 
%   numerical integration
% Outputs
% * Ke: [8,8] - the element stiffness matrix
% * fe: [8,1] - the element load vector (due to body load)
    
    [weights, points] = quadrilateral_quadrature(nquadpoints);
    
    
    Ke = zeros(8,8);
    fe = zeros(8, 1);
    
    for i = 1:nquadpoints^2
    
        xi = points(:, i);
        w = weights(i);
    
        N = bilinear_quadrilateral_reference_shape_values(xi);
    
        dNdxi = bilinear_quadrilateral_reference_shape_gradients(xi);
    
        J = calculate_jacobian(dNdxi, coords);
    
        dNdx = J' \ dNdxi;

        M = vectorize_shape_values(N, 2);
        Be = voigtize_shape_gradients(dNdx);
    
        Ke = Ke + Be' * D * Be * det(J) * w;
    
        fe = fe + M' * b * det(J) * w;
    
    end
end
