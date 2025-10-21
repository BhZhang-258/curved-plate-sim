function [B, gradB, hessB] = secondFundamentalForm(mesh,x,face,ojb_flag)
%   The second basic form of calculation



gradB = zeros(4,18);
hessB = zeros(18,18);
[II,gardII,hessII]=secondFundamentalFormEntries(mesh,x,face,ojb_flag);
B = [II(1)+II(2), II(1); II(1), II(1)+II(3)];

if ojb_flag>1
gradB(1,:) = gardII(1,:) + gardII(2,:);
gradB(2,:) = gardII(1,:) ;
gradB(3,:) = gardII(1,:) ;
gradB(4,:) = gardII(1,:) + gardII(3,:);
if ojb_flag>2
hessB(:,:,1) = hessII(:,:,1) + hessII(:,:,2);
hessB(:,:,2) = hessII(:,:,1) ;
hessB(:,:,3) = hessII(:,:,1) ;
hessB(:,:,4) = hessII(:,:,1) + hessII(:,:,3);
end
end
end




