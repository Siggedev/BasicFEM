function D = elastic_stiffness(E, nu)
% D = elastic_stiffness(E, nu)
%   Calculate the isotropic elastic tangent stiffness, `D`, in Voigt 
%   notation for the general 3d stress state.

    D = zeros(6,6);

    D(1:3, 1:3) = [1-nu, nu, nu; nu 1-nu, nu; nu, nu 1-nu];
    D(4:6, 4:6) = [0.5 - nu, 0, 0; 0, 0.5 - nu, 0; 0, 0, 0.5 - nu];
    
    D = E / ((1 + nu)* (1 - 2*nu)) * D;

end
