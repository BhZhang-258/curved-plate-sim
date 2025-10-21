function [consParams,mesh] = defConsParams(plateParams,mesh)
% This function defines the constrained parameters based on the physical
% struct's boundary conditions. 
%   


consParams = struct();

% Define fixed DOF
consInd = [];
temp=1;
temp1=1;

%% x Boundary simply supported

for i = 1:plateParams.nv
    
    xCurrent = getVertex(plateParams.xorig, i);
    x = xCurrent(1);
    y = xCurrent(2);

    if x<1e-3
        
        consInd(temp) = 3 * i - 2;
        temp=temp+1;
        
        consInd(temp) = 3 * i ; 
        temp=temp+1;
        PrescribedPoints(temp1) =i;
        temp1=temp1+1;
    end
    
    if y<1e-3
        consInd(temp) = 3 * i - 1;
        temp=temp+1;
        
    end

end



%%  

dummyInd = 1:plateParams.ndof;

dummyInd(consInd) = 0;
unconsInd = find(dummyInd>0);

consParams.unconsInd = unconsInd;
consParams.consInd = consInd;
consParams.PrescribedPoints =PrescribedPoints;

%% The edges marking the symmetric boundary conditions
mesh.cEOpp=zeros(mesh.nedges,1);
for i = 1:mesh.nedges
    
            v1 = mesh.EV(i,1);
            v2 = mesh.EV(i,2);
            v1_pos = getVertex(plateParams.xorig, v1);
            v2_pos = getVertex(plateParams.xorig, v2);
            % Axis of symmetry direction
            if (abs(v1_pos(1))==0) && (abs(v2_pos(1))==0)
                mesh.cEOpp(i) = 1;
            elseif (abs(v1_pos(2))==0) && (abs(v2_pos(2))==0)
                mesh.cEOpp(i) = 2;
            else
            continue; 
            end
        
        
        
    
end
end
