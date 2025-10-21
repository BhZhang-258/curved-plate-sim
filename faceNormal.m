function [n, derivative, hessian] = faceNormal(qi0,qi1,qi2,ojb_flag)
% Normal and its derivative in the DDG bending model
% Input:
%   mesh        : Connectivity structure of the mesh
%   x           : Current vertex position (3 x n)
%   face        : Index of the current triangular face
%   startidx    : Starting node index for the definition of the single element 
% Output:
%   n           : Normal vector
%   derivative  : Gradient of the surface with respect to the 9 degrees of freedom within the surface (3x9)
%   hess        : Hessian of the surface with respect to the 9 degrees of freedom within the surface (18x18x3)



derivative = zeros(3, 9);
   
hessian = zeros(9,9,3);


edge1 = qi1 - qi0;
edge2 = qi2 - qi0;


n = cross(edge1, edge2);
if ojb_flag>1

derivative(:, 1:3) = crossMat(qi2 - qi1);
derivative(:, 4:6) = crossMat(qi0 - qi2);
derivative(:, 7:9) = crossMat(qi1 - qi0);
if ojb_flag>2  


ex = [1; 0; 0];
ey = [0; 1; 0];
ez = [0; 0; 1];


for comp = 1:3
    switch comp
        case 1, ej = ex;
        case 2, ej = ey;
        case 3, ej = ez;
    end
    
    
    ejc = crossMat(ej);
    
    
    hessian(1:3, 4:6, comp) = - ejc;
    hessian(4:6, 1:3, comp) =   ejc;
    
    hessian(1:3, 7:9, comp) =    ejc;
    hessian(7:9, 1:3, comp) =  - ejc;
    
    hessian(4:6, 7:9, comp) =  - ejc;
    hessian(7:9, 4:6, comp) =    ejc;
end
end
end
end
