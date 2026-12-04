function D = elastic_stiffness_plane_stress(E, nu)
% D = elastic_stiffness_plane_stress(E, nu)
%   Calculate the isotropic elastic tangent stiffness, `D`, in Voigt 
%   notation for a stress state with plane stress.
    if nu == 1 || nu == -1
        error("nu cannot be 1 or -1");
    end
    D = zeros(3,3);
    
    D(1:3, 1:3) = [1, nu, 0; 
                   nu, 1, 0; 
                   0, 0, 0.5 - 0.5 * nu];
    
    D = E / (1 - nu^2) * D;
end

