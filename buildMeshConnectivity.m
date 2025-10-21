function mesh = buildMeshConnectivity(F)
% Input: F - n×3 triangular mesh matrix, each row represents the three vertex indices of a triangle (starting from 1)
% Output: A structure containing the mesh topological relationships, including the following fields: 
%       F, FE, FEorient, EV, EF, EOpp
%           F: All node numbers of a face
%           FE: All edge numbers of a face
%           FEorient: Whether the edge numbers recorded in FE are consistent with those in the edge list
%           EV: Node numbers corresponding to an edge
%           EF: Face number corresponding to an edge
%           EOpp: Opposite vertex of an edge

% Define struct
mesh = struct();

nfaces = size(F, 1);
mesh.nfaces = nfaces;
mesh.F = F;


% step1: all edge
allEdges = zeros(3*nfaces, 2);
faceIndices = zeros(3*nfaces, 1);
edgeInFace = zeros(3*nfaces, 1);

idx = 1;
for i = 1:nfaces
    for j = 1:3

        v1 = F(i, mod(j,3)+1);
        v2 = F(i, mod(j+1,3)+1);
        
        if v1 > v2
            allEdges(idx, :) = [v2, v1];
        else
            allEdges(idx, :) = [v1, v2];
        end
        
        faceIndices(idx) = i;
        edgeInFace(idx) = j;
        idx = idx + 1;
    end
end

% step2: edge list
[uniqueEdges, ~, ic] = unique(allEdges, 'rows');
nedges = size(uniqueEdges, 1);
mesh.nedges = nedges;
mesh.EV = uniqueEdges;

% step3: map for edge - face
mesh.EF = -ones(nedges, 2); 
mesh.EOpp = -ones(nedges, 2);

for i = 1:nedges
    mask = (ic == i);
    faces = faceIndices(mask);
    
    uniqueFaces = unique(faces);
    count = min(2, numel(uniqueFaces));
    mesh.EF(i, 1:count) = uniqueFaces(1:count);
end

% step4: face-edge FE
mesh.FE = zeros(nfaces, 3);
for i = 1:numel(ic)
    face = faceIndices(i);
    loc = edgeInFace(i);
    mesh.FE(face, loc) = ic(i);
end

% step5: The opposite vertex of the edge EOpp
for i = 1:nedges
    for j = 1:2
        faceID = mesh.EF(i, j);
        if faceID == -1, continue; end
        
        faceVerts = mesh.F(faceID, :);
        
        oppVert = setdiff(faceVerts, mesh.EV(i, :));
        mesh.EOpp(i, j) = oppVert;
    end
end

% step6: edge orient
mesh.FEorient = zeros(nfaces, 3);
for i = 1:nfaces
    for j = 1:3
        edgeID = mesh.FE(i, j);
        edgeVerts = mesh.EV(edgeID, :);
        
        v1 = mesh.F(i, mod(j,3)+1);
        v2 = mesh.F(i, mod(j+1,3)+1);
        
        if (v1 == edgeVerts(1)) && (v2 == edgeVerts(2))
            mesh.FEorient(i, j) = 0;
        else
            mesh.FEorient(i, j) = 1;
        end
    end
end
mesh.Fbendvert = -ones(nfaces, 6);
mesh.Fbenddof = -ones(nfaces, 18);
for i = 1:nfaces
    vert = mesh.F(i,:);
    index = getDof(vert);
    mesh.Fbendvert(i,1:3) = mesh.F(i, :);
    mesh.Fbenddof(i,1:9) = index;
    for j=1:3
        edgeID = mesh.FE(i,j);
        oppvert = setdiff(mesh.EOpp(edgeID,:),vert);
        mesh.Fbendvert(i,3+j) = oppvert;
        mesh.Fbenddof(i,9+j*3-2:9+j*3) = getDof(oppvert);
    end
    
    
end

end
