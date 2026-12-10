function sig = bilinear_quadrilateral_elastic_stress(D, coords, ae, nquadpoints)
% sig = linear_triangle_elastic_stress(D, coords, ae, nquadpoints)
% Calculate the stress in each quadrature point for a bilinear quadrilateral
% Inputs: D [3,3]       - elastic stiffness tensor (Voigt notation)
%         coords [2,4]  - element coordinates
%         ae [8,1]      - element displacement dofs
%         nquadpoints   - number of quadrature points in each direction
% Output: sig [3, nquadpoints^2] - stress in each quadrature point
    
    [~, points] = quadrilateral_quadrature(nquadpoints);
    
    sig = zeros(3, nquadpoints^2);
    
    for i = 1:nquadpoints^2
    
        xi = points(:,i);
    
        dNdxi = bilinear_quadrilateral_reference_shape_gradients(xi);
    
        J = calculate_jacobian(dNdxi, coords);
    
        dNdx = J' \ dNdxi;
    
        Be = voigtize_shape_gradients(dNdx);
    
        sig(:,i) = D * Be * ae;        
    end

end
