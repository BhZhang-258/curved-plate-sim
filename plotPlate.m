function plotPlate(X, F)
% This function visualizes the plate by plotting its nodal positions.
%
%   Input:
%       x - global DOF vector (ndof x 1)

x = X(1:3:end);
y = X(2:3:end);
z = X(3:3:end);


clf()
trimesh(F,x,y,z)
axis equal



drawnow

