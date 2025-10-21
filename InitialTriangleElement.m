function [tElement,plateParams] = InitialTriangleElement(plateParams, mesh)
%   Initialization Triangle Element
%
%   Input:
%       plateParams - the defined plate struct contains the physical and
%                   numerical parameters of the simulated system
%       mesh   - the triangle mesh  
%      
%
%   Output:
%       tElement  -  The stress-free configuration of the triangular unit
%                   includeing (abar,babr,thickness,mass...)


h = plateParams.r0;
rho = plateParams.rho;
nfaces = mesh.nfaces;
g = plateParams.g;
sum_m=0;
area = 0;
young = plateParams.Y;
poisson=plateParams.poisson;

plateParams.alpha = young * poisson / (1 - poisson * poisson);
plateParams.beta = young / 2 / (1 + poisson);

tElement = struct(  );

m=zeros(plateParams.ndof,1);
for i = 1:nfaces
    tElement(i).thicknesses(1) = h;
    tElement(i).thicknesses(2) = h;

    tElement(i).alpha(1) = plateParams.alpha;
    tElement(i).beta(1) = plateParams.beta;
    tElement(i).alpha(2) = plateParams.alpha;
    tElement(i).beta(2) = plateParams.beta;


    vi = getVertex(plateParams.xorig,mesh.F(i,1));
    vj = getVertex(plateParams.xorig,mesh.F(i,2));
    vk = getVertex(plateParams.xorig,mesh.F(i,3));
    
    
%%  shell
    tElement(i).abar_1= firstFundamentalForm(vi, vj, vk, 1);
    tElement(i).abar_2= firstFundamentalForm(vi, vj, vk, 1);

    tElement(i).bbar_1=  secondFundamentalForm(mesh,plateParams.xorig,i,1);
    tElement(i).bbar_2=  secondFundamentalForm(mesh,plateParams.xorig,i,1);
    
    
%%   
    area1=0.5*sqrt(det(tElement(i).abar_1));
    area2=0.5*sqrt(det(tElement(i).abar_2));
    tElement(i).m(1) = area1*rho*tElement(i).thicknesses(1)/2;
    tElement(i).m(2) = area2*rho*tElement(i).thicknesses(2)/2;
    tElement(i).area(1) = area1;
    tElement(i).area(2) = area2;
    tElement(i).g=[0,0,g];

    sum_m=sum_m+tElement(i).m(1)+tElement(i).m(2);
    press =[0,0,0];
    tElement(i).press = area1*press ;
    area =area+area1+area2;


    vert = mesh.F(i,:);
    
    index = getDof(vert);

    m(index) = m(index) + (tElement(i).m(1)+tElement(i).m(2)) / 3;
end


plateParams.m=m;
end
