function fe = bilinear_quadrilateral_elastic_neumann(t, tn, coords, facetnr, nquadpoints)
% function fe = bilinear_quadrilateral_elastic_neumann(t, tn, coords, facetnr, nquadpoints)
% Calculate the contribution to the element load vector due to the constant 
% traction, `t_total = t + tn * nhat`, on the facet, `facetnr`, of a 
% bilinear quadrilateral element. `nhat` is the normalized outwards normal
% vector from the facet. 
% Input: t [2x1      - boundary traction vector
%        tn [scalar] - outwards normal traction vector
%        coords[2x4] - element coordinates
%        facetnr     - The facet number where the heat flux is applied
%        nquadpoints - Number of quadrature points to use for numerical
%                      integration
% Output: fe [8x1]   - Local element load vector contribution
    if ~(size(t,1) == 2 & size(t, 2) == 1)
        error("Traction vector must be 2x1")
    elseif ~isscalar(tn)
        error("Normal traction must be scalar")
    elseif ~(size(coords,1) == 2 & size(coords, 2) == 4)
        error("Coords must be 2x4")
    elseif ~isscalar(facetnr)
        error("facetnr must be a scalar integer")
    elseif ~isscalar(nquadpoints)
        error("nquadpoints must be a scalar integer")
    end


    [weights, points] = line_quadrature(nquadpoints);

    fe = zeros(8, 1);

    for i = 1:nquadpoints

        xi_1D = points(:,i);
        w_q = weights(i);

        xi_2D = quadrilateral_facet_coords(xi_1D, facetnr);

        N = bilinear_quadrilateral_reference_shape_values(xi_2D);
        dN_dxi = bilinear_quadrilateral_reference_shape_gradients(xi_2D);

        J = calculate_jacobian(dN_dxi, coords);
        nw = quadrilateral_facet_weighted_normal(J, facetnr);
        nhat = nw/norm(nw);
        
        M = vectorize_shape_values(N, 2);
        t_total = t + tn * nhat;

        fe = fe + M' * t_total * norm(nw) * w_q;
    end
end
