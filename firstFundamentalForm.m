function [A, gradA, hessA] = firstFundamentalForm(vi, vj, vk,ojb_flag)
% DDG Geometric Calculation, calculating the first form, grad, and its hessian of the surface element
% Input: 
%   vi, vj, vk     : Coordinates of the three vertices ni, nj, nk of the current triangular face 
% Output:
%   A           : The first fundamental form
%   gradA       : The four components of the first fundamental form, representing the gradient with respect to the nodal degrees of freedom (4x9)
%   hess        : The four components of the first fundamental form, representing the hessian with respect to the nodal degrees of freedom (9x9x4)
gradA = zeros(4,9);
hessA = zeros(9,9,4);

e_1 = vj - vi;  
e_2 = vk - vi;   

A=[dot(e_1,e_1), dot(e_1,e_2);
   dot(e_2,e_1), dot(e_2,e_2)];

%%    
if ojb_flag>1


gradA(1, 1:3) = -2*e_1';   
gradA(1, 4:6) = 2*e_1';    

%
gradA(2, 1:3) = -e_1' - e_2';      
gradA(2, 4:6) = e_2';              
gradA(2, 7:9) = e_1';              


gradA(3, 1:3) = -e_2' - e_1';       
gradA(3, 4:6) = e_2';              
gradA(3, 7:9) = e_1';              


gradA(4, 1:3) = -2*e_2';          
gradA(4, 7:9) = 2*e_2';           
%%
if ojb_flag>2
    I3 = eye(3);
    Z3 = zeros(3);
    
    
    H1 = [
         2*I3, -2*I3,  Z3;
        -2*I3,  2*I3,  Z3;
          Z3,    Z3,   Z3;
    ];
    hessA(:,:,1) = H1;
    
    
    H2 = [
        2*I3, -I3, -I3;
        -I3,   Z3,  I3;
        -I3,   I3,  Z3;
    ];
    hessA(:,:,2) = H2;
    
    
    H3 = [
        2*I3, -I3, -I3;
        -I3,   Z3,  I3;
        -I3,   I3,  Z3;
    ];
    hessA(:,:,3) = H3;
    
    
    H4 = [
        2*I3,  Z3, -2*I3;
         Z3,   Z3,   Z3;
       -2*I3,  Z3,  2*I3;
    ];
    hessA(:,:,4) = H4;
end
end
end