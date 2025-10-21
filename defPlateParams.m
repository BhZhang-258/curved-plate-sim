function plateParams = defPlateParams(node, simParams)
% This function defines the a plate struct used for the DDG-based simulation
%   Input:
%       node - nodal coordinates of the rod (nv x 3)
%       edge - edge connectivity list (ne x 2)
%       triangle - mesh element list (nt x 3)
%       simParams - numerical parameters of the plate
%   Output:
%       plateParams - the defined plate struct contains the physical and
%       numerical parameters of the simulated system

% Define struct
plateParams = struct();

% Young's modulus
young = 4.5e8;
poisson = 0;

plateParams.Y = young;
plateParams.poisson = poisson;


% Plate thhickness
plateParams.r0 = 1e-2;

% Density
plateParams.rho = 135.11 ;

plateParams.g = 9.8;

% Viscosity
plateParams.viscosity = 1e1;

% Time step size
plateParams.dt = simParams.dt;



% total nodal number
[plateParams.nv, ~] = size(node);

% total DOF size
plateParams.ndof = 3 * plateParams.nv;

% DOF vector;
plateParams.x0 = zeros(plateParams.ndof, 1);

for c=1:plateParams.nv
    plateParams.x0( 3 * (c-1) + 1) = node(c,1);
    plateParams.x0( 3 * (c-1) + 2) = node(c,2);
    plateParams.x0( 3 * (c-1) + 3) = node(c,3);
end
plateParams.x = plateParams.x0;
plateParams.xorig = plateParams.x0;

% Velocity vector
plateParams.u = (plateParams.x - plateParams.x0) / plateParams.dt;

end
