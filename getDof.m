function golbalDof = getDof(v)
% This function extracts the 3d coordinate of the i-th edge from the global 
% DOF vector.
%
%   Input:
%       
%       v - index of the node to extract (1-based)
%
%   Output:
%       global degrees of freedom vector (ndof x 1)

for i=1:numel(v)

    golbalDof(3*i-2:3*i) = 3*v(i)-2:3*v(i);
end
end