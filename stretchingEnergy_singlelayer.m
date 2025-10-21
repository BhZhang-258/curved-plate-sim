function [energy, derivative, hessian] = stretchingEnergy_singlelayer(mesh, x, restState, face,ojb_flag)
% Calculation of tensile energy for St.VK material 
% Input:
%   mesh        : Connectivity structure of the mesh
%   curPos      : Current vertex positions (n x 3)
%   restState   : Static state structure (containing parameters for two layers of materials)
%   face        : Current triangle face indices 
% Output:
%   energy      : Stretch energy value
%   grad        : Energy gradient (1x9)
%   hess        : Energy Hessian (9x9)


derivative = zeros(9,1);
hessian = zeros(9);


abar_1 = restState.abar_1;


h_1 = restState.thicknesses(1);
coeff1 = h_1/4;
abarinv_1 = inv(abar_1);
dA_1 = 0.5*sqrt(det(abar_1));
lameAlpha_1 = restState.alpha(1);
lameBeta_1 = restState.beta(1);


vi = getVertex(x,mesh.F(face,1));
vj = getVertex(x,mesh.F(face,2));
vk = getVertex(x,mesh.F(face,3));


[A , gradA ,hessA]=firstFundamentalForm(vi,vj,vk,ojb_flag);


M1 = abarinv_1* (A - abar_1);



StVK1 = 0.5 * lameAlpha_1 * trace(M1)^2 + lameBeta_1 * trace(M1 * M1);

energy = coeff1 * dA_1 * StVK1 ;

%% derivative
if ojb_flag>1
temp1 = lameAlpha_1 * trace(M1) * abarinv_1 + 2 * lameBeta_1 * M1 * abarinv_1; %#ok<*MINV>

temp_vec1 = reshape(temp1, [], 1);

derivative = coeff1 * dA_1 * (gradA' * temp_vec1);

%% hessian
if ojb_flag>2



abarinv_vec1 = reshape(abarinv_1, [], 1); 


inner1 = gradA' * abarinv_vec1; % 9×1 


hessian = hessian + (coeff1 * dA_1)*lameAlpha_1 * (inner1 * inner1'); 


Mainv1 = M1 * abarinv_1;


Mainv_vec1 = reshape(Mainv1, [], 1);     % 4×1



for i = 1:4
    
    coeff_i1 = lameAlpha_1 * trace(M1) * abarinv_vec1(i) + ...
              2 * lameBeta_1 * Mainv_vec1(i);
    
    
    hessian = hessian + (coeff1 * dA_1)*coeff_i1 * squeeze(hessA(:,:,i));
end


%  Beta 
inner001 = abarinv_1(1,1) * gradA(1,:) + abarinv_1(1,2) * gradA(3,:);       %inner(1,1)=abarinv_1(1,1) * gardA(1,1) + abarinv_1(1,2) * gardA(2,1); 
inner011 = abarinv_1(1,1) * gradA(2,:) + abarinv_1(1,2) * gradA(4,:);       %inner(1,2)=abarinv_1(1,1) * gardA(1,2) + abarinv_1(1,2) * gardA(2,2);
inner101 = abarinv_1(2,1) * gradA(1,:) + abarinv_1(2,2) * gradA(3,:);       %inner(2,1)=abarinv_1(2,1) * gardA(1,1) + abarinv_1(2,2) * gardA(2,1);
inner111 = abarinv_1(2,1) * gradA(2,:) + abarinv_1(2,2) * gradA(4,:);       %inner(2,2)=abarinv_1(2,1) * gardA(1,2) + abarinv_1(2,2) * gardA(2,2);


hessian = hessian + (coeff1 * dA_1)* 2 * lameBeta_1 * (inner001' * inner001);
hessian = hessian + (coeff1 * dA_1)* 2 * lameBeta_1 * (inner011' * inner101 + inner101' * inner011);
hessian = hessian + (coeff1 * dA_1)* 2 * lameBeta_1 * (inner111' * inner111);

end
end
  
end



