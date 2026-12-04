function D = elastic_stiffness_plane_strain(E, nu)
% D = elastic_stiffness_plane_strain(E, nu)
%   Calculate the isotropic elastic tangent stiffness, `D`, in Voigt 
%   notation for a plane strain stress state. 
    D = zeros(3,3);
    
    D(1:3, 1:3) = [1- nu, nu, 0; nu, 1-nu, 0; 0, 0, 0.5-nu];
    
    D = E / ((1 + nu)*(1 - 2*nu)) * D;
end
