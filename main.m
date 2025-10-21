
%% DDG tutorial, 3d_surface, Case x: cruved plate
clear 

clc;

fprintf('cruved plate  \n');

%% 构建网格并剖分为三角形


[points,triangles]=eq_TriangleMesh(3,0.5,5);

press=[0,0,0];

% Numerical parameter  
simParams = defSimParams();

% Mesh connect
mesh = buildMeshConnectivity(triangles);

% Matrial
plateParams = defPlateParams(points,simParams);

%%
figure(1);
plotPlate(plateParams.x,mesh.F);

% Build boundary condition
[consParams,mesh] = defConsParams(plateParams,mesh); 

% Build Triangle Element
[rest_state,plateParams] = InitialTriangleElement(plateParams, mesh);   


%%


rr=[10,2,1];
%%  
for i=1:3
consParams.r=rr(i);
     %step1
     
     [xend ]=newton_optimizer(mesh, plateParams.x, rest_state,consParams);

     plateParams.x=xend;
     result=reshape(xend,3,[]);
     cur_pos = result';
     

     line1=[];line2=[];line3=[];line4=[];
for j=1:plateParams.nv
    x=plateParams.xorig(j*3-2);
    y=plateParams.xorig(j*3-1);
    if x==0
        line1=[line1,result(:,j)];
    end
    if y==0
        line2=[line2,result(:,j)];
    end
    if y==0.5
        line3=[line3,result(:,j)];
    end
    if x==3
        line4=[line4,result(:,j)];
    end

end
figure(3);
hold on
plot(line2(1,:),line2(3,:),line3(1,:),line3(3,:))

end
close





