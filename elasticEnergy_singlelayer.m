function [energy, grad , hessian] = elasticEnergy_singlelayer(mesh, x, rest_state, is_proj,ojb_flag)
% This function is used to calculate the elastic potential energy, 
%       elastic internal force, and elastic Hessian.
%  input:
%       mesh: is used to determine the adjacency of elements, 
%       x: represents the current node coordinates, 
%       rest_state: defines the stress-free state.
%       is_proj:  is used to confirm whether to perform matrix projection (eliminating all negative eigenvalues in the stiffness matrix).
%       ojb_flag:   is used to confirm whether it is necessary to calculate the gradient and Hessian to speed up the calculation process.


nfaces = mesh.nfaces;  
nverts = numel(x)/3;   



Es = 0;
Fs = zeros(3*nverts , 1);
Js = sparse(3*nverts ,3*nverts );

Eb = 0;
Fb = zeros(3*nverts , 1);
Jb = sparse(3*nverts ,3*nverts );

%% stretching Energy

for i = 1:nfaces
    
    [dEs, dFs, dJs] = stretchingEnergy_singlelayer(...
        mesh, x, rest_state(i), i,ojb_flag);
    
    %%
    if is_proj
        dJs = projSymMatrix(dJs, 'maxzero');
    end
    %%
    
    vert = mesh.F(i,:);
    
    index = getDof(vert);
    
    Es = Es + dEs;
    if ojb_flag>1

    Fs(index) = Fs(index) + dFs;

    if ojb_flag>2
    
    dJs_sparse = sparse(dJs);
    [rows, cols, vals] = find(dJs_sparse);
    global_rows = index(rows);
    global_cols = index(cols);
    
    temp_matrix = sparse(global_rows, global_cols, vals, size(Js,1), size(Js,2));
   
    Js = Js + temp_matrix;
    end
    end
    
    
end

%% bending Energy

for i = 1:nfaces
    

    [dEb, dFb, dJb] = bendingEnergy_singlelayer(...
        mesh, x, rest_state(i), i,ojb_flag);
    if is_proj
        dJb = projSymMatrix(dJb, 'maxzero');
    end


    
    indext = mesh.Fbenddof(i,:);
    
    
    localidx = find(indext>0);         
    index = indext(localidx);
    
    dFb = dFb(localidx);
    dJb = dJb(localidx,localidx);

    Eb = Eb + dEb;
    if ojb_flag>1
    Fb(index) = Fb(index) + dFb;

    if ojb_flag>2
    
    dJb_sparse = sparse(dJb);
    [rows, cols, vals] = find(dJb_sparse);
    global_rows = index(rows);
    global_cols = index(cols);
    
    temp_matrix = sparse(global_rows, global_cols, vals, size(Jb,1), size(Jb,2));
    
    Jb = Jb + temp_matrix;

    end
    end

end

%%
energy = Es + Eb;
grad = Fs + Fb;
hessian = Js + Jb;


end







