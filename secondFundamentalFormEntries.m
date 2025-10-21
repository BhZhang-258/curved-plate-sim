function [SFF,gardSFF,hessSFF]=secondFundamentalFormEntries(mesh,x,face,ojb_flag)
% Construction method of "mid-edge shape operator" in the DDG bending model
% Input:
%   mesh        : Connectivity structure of the mesh
%   x           : Current vertex position (3 x n)
%   face        : Current triangle face index 
% Output:
%   SFF      : The second basic form of the three subsystems of the curved element (3, 1) vector
%   gardSFF  : The gradient of the curved element with respect to 6 nodes and 18 degrees of freedom (3x18)
%   hess     : The Hessian of the curved element with respect to 6 nodes and 18 degrees of freedom (18x18x3)

gardSFF = zeros(3,18);
hessSFF = zeros(18,18,3);
cfaceidx =  mesh.F(face,:);

qc = zeros(3,3);
for i = 1:3
    qc(:,i) = getVertex(x,cfaceidx(i));
end


[cNormal, dcn, hcn] = faceNormal(qc(:,1),qc(:,2),qc(:,3),ojb_flag);


oppNormals = zeros(3, 3);      
dn = zeros( 3, 9, 3);          
hn = zeros( 9, 9 ,3,3);        


for i = 1:3  
   
    edge_idx = mesh.FE(face, i);
    edge_orient = mesh.FEorient(face,i);
    edge_vert = mesh.EV(edge_idx,:);

    edge_vert = edge_vert([1 2] + edge_orient*[1 -1]);
    
    oppvert = mesh.Fbendvert(face,3+i);

    v2 = getVertex(x,edge_vert(2) );
    v3 = getVertex(x,edge_vert(1) );
    
    if oppvert ~= -1  
    v1 = getVertex(x,oppvert );
        
        
       
         [oppNormal_temp, dn_temp, hn_temp] = faceNormal(v1,v2,v3,ojb_flag);
         oppNormals(:,i)   = oppNormal_temp;
         dn(:,:,i) = dn_temp;
         hn(:,:,:,i) = hn_temp;
    elseif mesh.cEOpp(edge_idx) ~=0      %Symmetrical boundary
            
            
            vec = v3 - v2;
            sysaxi=[0;0;0];
            if mesh.cEOpp(edge_idx)<=3
            sysaxi(mesh.cEOpp(edge_idx))=1;
            else
            sysaxi(mesh.cEOpp(edge_idx)-3)=-1;    
            end
            
            oppNormal=cross(sysaxi,vec/norm(vec))*1e5;
            
            
            oppNormals(:,i) = oppNormal;
             
    end
end



II = zeros(3,1);
for i = 1:3
    

    oppNormal = oppNormals(:,i);
    mvec = oppNormal + cNormal;     
    mnorms = norm(mvec);

    ip1 = mod(i, 3)+1 ;
    ip2 = mod(i+1, 3)+1 ;

    qvec = qc(:,ip1) + qc(:,ip2) - 2.0 * qc(:,i);
    derivative = zeros(3,18); % 3×18
    

    col_i   = (3*(i-1)+1):(3*i);     % 3*i
    col_ip1 = (3*(ip1-1)+1):(3*ip1); % 3*ip1
    col_ip2 = (3*(ip2-1)+1):(3*ip2); % 3*ip2

    
    col_9_i = (9 + 3*(i-1)+1):(9+3*i);

    

    diff_vec = qc(:,ip1) + qc(:,ip2) - 2*qc(:,i);       
    II(i) = dot(diff_vec, oppNormal) / mnorms;          
    SFF = II;

        %%  
        if ojb_flag>1
        
        
        dqvec_dq =zeros(3, 18);
        dqvec_dq(:, col_i)   = -2 * eye(3);
        dqvec_dq(:, col_ip1) = eye(3);
        dqvec_dq(:, col_ip2) = eye(3);
        
        dN_dq = dn(:,:,i);
        doppN_dq = zeros(3, 18);
        doppN_dq(:, col_9_i) = dN_dq(:,1:3);

        doppN_dq(:, col_ip2) = dN_dq(:,4:6);
        doppN_dq(:, col_ip1) = dN_dq(:,7:9);
        
        Q3=zeros(3,3);
        dcn_dq = [dcn , Q3,Q3,Q3];
        dm_dq = doppN_dq + dcn_dq;
        
        
        term1 = 1/mnorms*(dqvec_dq'*oppNormal);
        term2 = 1/mnorms*(doppN_dq'*qvec);
        term3 =  (qvec' * oppNormal) / mnorms^3 * (dm_dq'*mvec);
        dII_dq = term1 + term2 - term3;
        gardSFF(i,:) = dII_dq';
        %%  
        if ojb_flag>2
           
            hess_opNorm_disord = hn(:,:,:,i);
            f = qvec'*oppNormal;
    
    
            Gradf = (dqvec_dq'*oppNormal)+(doppN_dq'*qvec);
            Hessf = (dqvec_dq' * doppN_dq) + (doppN_dq' * dqvec_dq);
    
    
            
            term3 = zeros(18,18);
            local_cols = [col_9_i, col_ip2, col_ip1];  
            for k = 1:3
                Hk = hess_opNorm_disord(:,:,k);  % 9x9
                term3(local_cols, local_cols) = term3(local_cols, local_cols) + qvec(k) * Hk;
            end
            Hessf = Hessf + term3;
            
            
            g = mnorms;
            Gradg = 1/mnorms*(dm_dq'*mvec);
            
    
            term1 = (dm_dq' * dm_dq) ;
        
            mhat = mvec / mnorms;
            term2 = zeros(18,18);
                local_cols = [col_9_i, col_ip2, col_ip1];  
                for k = 1:3
                    Hk_op = hess_opNorm_disord(:,:,k);  % 9x9
                    Hk_cn = hcn(:,:,k);  % 9x9
                    proj = 1 - (mhat(k))^2;
                    
                    term2(local_cols, local_cols) = term2(local_cols, local_cols) + proj * Hk_op;
        
                    
                    term2(1:9, 1:9) = term2(1:9, 1:9) + proj * Hk_cn;
                end
        
        Hessg = term1 + term2;
        Hessg = Hessg/mnorms;
        
        HessII = (1/g) * Hessf - (1/g^2) * ((Gradf*Gradg') + (Gradg*Gradf'))- (1/g^2) *f *  Hessg + (1/g^3*2*f)*(Gradg*Gradg');
        
        hessSFF(:,:,i) = HessII;
    
    
            
        end
        end
end

end
