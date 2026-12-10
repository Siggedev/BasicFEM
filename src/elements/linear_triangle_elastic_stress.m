function sig = linear_triangle_elastic_stress(D, coords, ae, nquadpoints)
% sig = linear_triangle_elastic_stress(D, coords, ae, nquadpoints)
% Calculate the stress in each quadrature point for a linear triangle
% Inputs: D [3,3]       - elastic stiffness tensor
%         coords [2,3]  - element coordinates
%         ae [6,1]      - element displacement dofs
%         nquadpoints   - number of quadrature points
% Output: sig [3, nquadpoints] - stress in each quadrature point
    
    [~, points] = triangle_quadrature(nquadpoints);
    
    sig = zeros(3, nquadpoints);

    for i = 1:nquadpoints
        
        xi = points(:,i);
        
        dNdxi = linear_triangle_reference_shape_gradients(xi);

        J = calculate_jacobian(dNdxi, coords);

        dNdx = J' \ dNdxi;

        Be = voigtize_shape_gradients(dNdx);

        sig(:,i) = D * Be * ae;        
    end
end
