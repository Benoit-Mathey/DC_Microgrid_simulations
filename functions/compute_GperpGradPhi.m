function out = compute_GperpGradPhi(u,s,active,grad_g,WBBW,V_ref,eps)

%==========================================================
% Compute gradient of the objective
%==========================================================

grad_phi = [ ...
    eps(1)*u;
    eps(2)*WBBW*s(1:4);
    zeros(4,1);
    eps(3)*(s(9:12)-V_ref)];

%==========================================================
% Active constraint Jacobian
%==========================================================

active_logic = logical(active);
grad_g_sigma = grad_g(active_logic,:);

%==========================================================
% Compute projected gradient
%==========================================================

Gperp = null(grad_g_sigma)';   % rows form a basis of ker(grad_g_sigma)

if isempty(Gperp)
    out = zeros(size(grad_phi));
else
    out = Gperp' * (Gperp * grad_phi);
end

end