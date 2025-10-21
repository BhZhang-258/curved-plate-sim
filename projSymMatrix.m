function A = projSymMatrix(A, projType)



if strcmpi(projType, 'none')
    return; 
end


[V, D] = eig(A, 'matrix'); 
d = diag(D); 


if d(1) >= 0
    return; 
end


n = size(A, 1);
for i = 1:n
    if d(i) < 0
        switch lower(projType)
            case 'maxzero'
                d(i) = 0; 
            case 'abs'
                d(i) = -d(i); 
            otherwise
                warning('Unknown projection type, using maxZero instead');
                d(i) = 0; 
        end
    else
        break; 
    end
end


A = V * diag(d) * V'; 


A = (A + A')/2; 
end