function hu = steadyStateMap(u,V0,Rt,R,Beta,Zl,Pl, Il_add,Vc)

% Computes the steady-state map
%
% y = [It* ; I* ; V*]
%
% Inputs:
%   u    : input vector
%   V0   : initial guess for voltages (use previous solution)
%

n = length(u);

% fsolve options
options = optimoptions('fsolve',...
    'Display','off',...
    'Algorithm','levenberg-marquardt',...
    'FunctionTolerance',1e-12,...
    'StepTolerance',1e-12);

% Solve nonlinear equilibrium equation
V = fsolve(@(V) equilibriumEquation(V,u,Rt,R,Beta,Zl,Pl, Il_add,Vc),V0,options);

% Compute remaining steady-state variables
It = Rt \ (u - V);
I  = -R \ (Beta'*V);

% Complete steady-state map
hu = [It;
     I;
     V];

end

