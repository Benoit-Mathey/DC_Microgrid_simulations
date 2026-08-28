function zdot = compute_zdot_V2(u,s,y,...
active, g, grad_g, WBBW,...
V_ref, V_m, V_M, eps)


% compute grad_phi
grad_phi=[eps(1)*u;
    eps(2)*WBBW*s(1:4);
    zeros(4,1);
    eps(3)*(s(9:12)-V_ref)];

active_logic=logical(active);

g_sigma=g(active_logic);
grad_g_sigma = grad_g(active_logic,:);


out_1=grad_g_sigma'/(grad_g_sigma*grad_g_sigma')*g_sigma;

% Gperp=null(grad_g_sigma)'; %null give the transpose of what we are looking for
% if isempty(Gperp)
%     Gperp_0=zeros(1,16);
%     out_2=Gperp_0'*Gperp_0;
% else
%     out_2=Gperp'*Gperp;
% end
out_2=eye(16)-pinv(grad_g_sigma)*grad_g_sigma;

zdot=-eps(4)*out_1-eps(5)*out_2*grad_phi;

end
