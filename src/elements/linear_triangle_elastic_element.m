function [Ke, fe] = linear_triangle_elastic_element(D, b, coords, nquadpoints)
% [Ke, fe] = linear_triangle_elastic_element(D, b, coords, nquadpoints)
% Calculate the element stiffness and load vector for linear elasticity
% on a linear triangle element, with constant stiffness, `D`, and 
% constant body force (per area), `b`. Use `nquadpoints` to perform the
% numerical quadrature.
% Inputs
% * D: [3,3] - elasticity tensor following Hooke's law
% * b: [2,1] - body load (per area)
% * coords: [2,3] - nodal coordinates of the element
% * nquadpoints: [1] - Number of quadrature points for numerical integration
% Outputs
% * Ke: [6,6] - the element stiffness matrix
% * fe: [6,1] - the element load vector (due to body load)

    [weights, points] = triangle_quadrature(nquadpoints);

    Ke = zeros(6,6);
    fe = zeros(6,1);

    for i = 1:nquadpoints
        
        xi = points(:,i);
        w_q = weights(i);

        N = linear_triangle_reference_shape_values(xi);

        dNdxi = linear_triangle_reference_shape_gradients(xi);

        J = calculate_jacobian(dNdxi, coords);
        
        dNdx = J' \ dNdxi;

        M = vectorize_shape_values(N, 2);
        Be = voigtize_shape_gradients(dNdx);

        Ke = Ke + Be' * D * Be * det(J) * w_q;

        fe = fe + M' * b * det(J) * w_q;
    
    end
end
