function [gEnergy, Fg, Jg] = getFpress(mesh,x,rest_state)
% This function computes the gravitational force and jacobian of the simulated system.

%
% Output: Fg - gravitational forces (ndof x 1)
%         Jg - gravitational jacobian (ndof x ndof)



dof = numel(x);
nv = dof/3;
press = zeros(dof, 1);

for i = 1:mesh.nfaces
    dpress = rest_state(i).press/3;
    
    vert = mesh.F(i,:);
    
    index = getDof(vert);
    dpress=[dpress';dpress';dpress'];
    press(index) = press(index) + dpress ;
   
end


gEnergy = press' * x;
Fg = press;
Jg = zeros(dof, dof);
end
