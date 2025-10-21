function [energy, derivative, hessian] = bendingEnergy_singlelayer(mesh, x, restState, face,ojb_flag)
% Calculation of bending energy for St.VK material
% Input:
%   mesh        : Connectivity structure of the mesh
%   x          : Current vertex positions (3 x n)
%   restState   : Static state structure
%   face        : Current triangle face index 
% Output:
%   energy      : Stretch energy value
%   derivative  : Energy gradient (18x1)
%   hess        : Energy Hessian (18x18)


hessian = zeros(18);
derivative = zeros(18,1);

abar_1 = restState.abar_1;

bbar_1 = restState.bbar_1;


h1 = restState.thicknesses(1);
coeff1 = h1^3/12;
abarinv1 = inv(abar_1);
dA1 = 0.5*sqrt(det(abar_1));
lameAlpha1 = restState.alpha(1);
lameBeta1 = restState.beta(1);



%   secondFundamental、grad、hessian
[B , gradB ,hessB]=secondFundamentalForm(mesh, x, face,min(ojb_flag,2));

%   neo-Euclid bend strain
M1 = abarinv1* (B - bbar_1);



StVK1 = 0.5 * lameAlpha1 * trace(M1)^2 + lameBeta1 * trace(M1 * M1);


energy = coeff1 * dA1 * StVK1 ;

%% derivative
if  ojb_flag>1

temp1 = 0.5 * lameAlpha1 * trace(M1) * abarinv1 +  lameBeta1 * M1 * abarinv1; %#ok<*MINV>
temp_vec1 = reshape(temp1, [], 1);
derivative = 2 * coeff1 * dA1 * (gradB' * temp_vec1);   



%% hessian
if  ojb_flag>2


abarinv1_vec = reshape(abarinv1, [], 1); 

inner1 = gradB' * abarinv1_vec; % 18×1 
hessian = hessian + coeff1 * dA1 * lameAlpha1 * (inner1 * inner1'); % 18×18 


% ================== 1 ==================
inner001 = abarinv1(1,1) * gradB(1,:) + abarinv1(1,2) * gradB(3,:);
inner011 = abarinv1(1,1) * gradB(2,:) + abarinv1(1,2) * gradB(4,:);
inner101 = abarinv1(2,1) * gradB(1,:) + abarinv1(2,2) * gradB(3,:);
inner111 = abarinv1(2,1) * gradB(2,:) + abarinv1(2,2) * gradB(4,:);

hessian = hessian +  coeff1 * dA1 * 2 * lameBeta1 * ( ...
            (inner001' * inner001)...
            +(inner011' * inner101) + (inner101' * inner011)...
            +(inner111' * inner111));



hessian = 0.5*(hessian+hessian');

end
end
end



