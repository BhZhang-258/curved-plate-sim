function [nodes,triangles]=eq_TriangleMesh(L,W,i)
% This function generates a triangular mesh
%   Input: 
%       L: Length
%       W: Width
%       i: Mesh density
%
%   Output:
%       nodes - n*3 node matrix
%       triangles - m*3 triangular matrix

a = 1/2/i;  


dy = sqrt(3)/2 * a;


nodes = [];
triangles = [];
% num of row and col
n_row = ceil(1 / dy);
n_col = ceil(1 / a);
dy=1/n_row;


n_col = n_col*L/W ;

for i = 0:n_row
    for j = 0:n_col
        x0 = j * a + mod(i,2) * a/2;  
        y0 = i * dy;

        if x0 > L/W 
            nodes = [nodes; L/W, y0];
            nodes = [nodes; 0, y0];
            continue
        end
        
        nodes = [nodes; x0, y0];
         
    end
end


triangles =delaunay(nodes);
nodes = nodes*W;
nodes = [nodes,zeros(size(nodes,1),1)];


end