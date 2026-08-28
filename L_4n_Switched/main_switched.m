%% =========================================================
%  DC MICROGRID LTI STATE-SPACE MODEL
%  Based on:
%  "Distributed control of DC microgrids using primal-dual dynamics"
%
%  x = [It ; Iline ; V]
%
%  States:
%     It    -> generated currents
%     Iline -> line currents
%     V     -> PCC voltages
%
%  Continuous-time model:
%
%     x_dot = A x + B u + E Il
%
% =========================================================

clear;
clc;
close all;

% =========================================================
% NETWORK SIZE
%% =========================================================

n = 4;      % number of DGUs
m = 4;      % number of lines

% =========================================================
% ELECTRICAL PARAMETERS
% =========================================================

% Converter inductances
Lt = diag([2e-3 2e-3 2e-3 2e-3]);

% Converter resistances
Rt = diag([0.15 0.15 0.15 0.15]);

% PCC capacitors
Ct = diag([4.7e-3 4.7e-3 4.7e-3 4.7e-3]);

% Line inductances
L = diag([0.8e-3 0.8e-3 0.8e-3 0.8e-3]);

% Line resistances
R = diag([0.08 0.08 0.08 0.08]);

% Load impedances
Zl = diag([4.5 5.5 4.8 6]);

% LOAD CURRENT DISTURBANCE
Il_0 = [5; 15; 2; 10];
Il_1 = [5;15;75;10];
Il_2 = [0;0;-75;50];
t_load1=5; % Load added at 5 seconde
t_load2=12; 

Pl=zeros(4,1);
Pl_0=zeros(4,1);

Vc=0.5*ones(4,1);



% INCIDENCE MATRIX
%
% Example topology:
%
%    1 ---- 2
%    |      |
%    4 ---- 3
%
Binc = [
     1  0  0 -1;
    -1  1  0  0;
     0 -1  1  0;
     0  0 -1  1
];

% =========================================================
% STATE-SPACE MATRICES

A11 = -inv(Lt)*Rt;
A12 = zeros(n,m);
A13 = -inv(Lt);

A21 = zeros(m,n);
A22 = -inv(L)*R;
A23 = -inv(L)*Binc';

A31 = inv(Ct);
A32 = inv(Ct)*Binc;
A33 = -inv(Ct)*inv(Zl);

A = [
    A11 A12 A13;
    A21 A22 A23;
    A31 A32 A33
];

B = [
    inv(Lt);
    zeros(m,n);
    zeros(n,n)
];

% Disturbance matrix (constant-current loads)
E = [
    zeros(n,n);
    zeros(m,n);
    -inv(Ct)
];

% OUTPUT MATRIX
C = eye(2*n + m);

D = zeros(2*n + m,n);

% Augmented system to include constant-current load disturbance
B_aug = [B E];

D_aug = zeros(2*n+m , 2*n);

sys = ss(A,B_aug,C,D_aug);


% =========================================================
% SIMULATION PARAMETERS

Tend = 10;

eps1=0.1; % penalty on u
eps2=1; % penalty on current sharing
eps3=1; % penalty on voltage regulation to V*
eps4=10; % tuning of constraint correction
eps5=10; % tuning of gradient descent

eps=[eps1, eps2, eps3, eps4, eps5];

W = eye(n);

WBBW=W'*Binc*Binc'*W;

V_ref=48;
V_ref_vect=V_ref*ones(n,1);

V_m = 0.95*V_ref*ones(n,1);
V_M = 1.05*V_ref*ones(n,1);

grad_hu=-inv(A)*B;

grad_geq_u=[-grad_hu];
grad_gineq_u=[zeros(n,n); zeros(n,n)];
grad_g_u=[grad_geq_u; grad_gineq_u];

grad_geq_s=[eye(12)];
grad_gineq_s=[zeros(n), zeros(n), -eye(n);
    zeros(n), zeros(n), eye(n)];
grad_g_s=[grad_geq_s;grad_gineq_s];

grad_g=[grad_g_u, grad_g_s];

% initialized at SS
u0 = V_ref*ones(4,1);
lambdas0 = zeros(8,1);
x0 = -A\(B*u0);
% initialized at SS
u0 = 52*ones(4,1);
lambdas0 = zeros(8,1);

V0=48*ones(4,1);
y0=steadyStateMap(u0,V0,Rt,R,Binc,Zl,zeros(4,1), Il_0,0.5*ones(4,1));
%x0=zeros(12,1);

active_0=logical([ones(12,1);zeros(8,1)]);

% dwell time
delta_t=0.7;


%% Parameters for fmincon

% Load parameters
param.m = m;
param.n = n;
param.Rt = Rt;
param.R  = R;
param.Zl_inv = inv(Zl);
param.Il     = Il_0;
param.Pl     = Pl;
param.Vc     = Vc;
param.eps1 = eps1;
param.eps2 = eps2;
param.eps3 = eps3;
param.Binc = Binc;
param.W    = W;
param.Vref = V_ref;
param.Vm = V_m;
param.VM = V_M;

% %% =========================================================
% % Compute equilibrium (fmincon)

% 1_____________________________________________
param.Il     = Il_0;
param.Pl     = Pl_0;
lb = [-inf(m,1); V_m];
ub = [ inf(m,1); V_M];
z0 = [u0; x0(9:12)];
options = optimoptions('fmincon',...
                       'Algorithm','sqp',...
                       'Display','iter');
zstar1 = fmincon( ...
    @(z) cost_function(z,param), ...
    z0, ...
    [],[],[],[], ...
    lb, ...
    ub, ...
    @(z) equilibrium_constraints(z,param), ...
    options);

ustar1 = zstar1(1:m);
Vstar1 = zstar1(m+1:end);
Itstar1 = Rt\(ustar1 - Vstar1);
Istar1  = -R\(Binc'*Vstar1);
zstar1_=[ustar1;Itstar1; Istar1; Vstar1];

% 2_____________________________________________
param.Il     = Il_1;
param.Pl     = Pl_0;
lb = [-inf(m,1); V_m];
ub = [ inf(m,1); V_M];
z0 = [u0; x0(9:12)];
options = optimoptions('fmincon',...
                       'Algorithm','sqp',...
                       'Display','iter');
zstar2 = fmincon( ...
    @(z) cost_function(z,param), ...
    z0, ...
    [],[],[],[], ...
    lb, ...
    ub, ...
    @(z) equilibrium_constraints(z,param), ...
    options);

ustar2 = zstar2(1:m);
Vstar2 = zstar2(m+1:end);
Itstar2 = Rt\(ustar2 - Vstar2);
Istar2  = -R\(Binc'*Vstar2);
zstar2_=[ustar2;Itstar2; Istar2; Vstar2];


function [c,ceq] = equilibrium_constraints(z,param)

m = param.m;

u = z(1:m);
V = z(m+1:end);

It = param.Rt\(u - V);
I  = -param.R\(param.Binc'*V);

Vc = param.Vc;

if all(V >= Vc)

    IL = param.Zl_inv*V ...
       + param.Il ...
       + param.Pl./V;

else

    IL = (param.Zl_inv + diag(param.Pl./Vc.^2))*V ...
       + param.Il;

end

ceq = It + param.Binc*I - IL;

c = [];
end



function J = cost_function(z,param)

m = param.m;

u = z(1:m);
V = z(m+1:end);

% Equilibrium converter currents
It = param.Rt \ (u - V);

% Cost terms
J1 = 0.5*param.eps1*(u'*u);

J2 = 0.5*param.eps2*norm(param.Binc'*param.W*It)^2;

J3 = 0.5*param.eps3*norm(V - param.Vref)^2;

J = J1 + J2 + J3;

end

%% =========================================================
%Simulink Simulation
% set_param('DCgrid_Switched_ideal', ...
%     'SolverType', 'Fixed-step', ...
%     'FixedStep', '1e-4');
% out=sim("DCgrid_Switched_ideal.slx", "StopTime",num2str(Tend));

% set_param('DCgrid_Switched', ...
%     'SolverType', 'Fixed-step', ...
%     'FixedStep', '1e-4');
% out=sim("DCgrid_Switched.slx", "StopTime",num2str(Tend));

% set_param('DCgrid_Switched_V2', ...
%     'SolverType', 'Fixed-step', ...
%     'FixedStep', '1e-4');
% out=sim("DCgrid_Switched_V2.slx", "StopTime",num2str(Tend));

set_param('DCgrid_Switched_V3', ...
    'SolverType', 'Fixed-step', ...
    'FixedStep', '1e-3');
out=sim("DCgrid_Switched_V3.slx", "StopTime",num2str(Tend));

V_out=out.V_out.Data;
It_out=out.It_out.Data;
t_out=out.tout;
g_eval=out.g.Data;
gdot_eval=out.gdot.Data;
switching_eval=out.switching.Data;
s_V_eval=out.s_V.Data;

switching_vect=-switching_eval(:,1:4)+switching_eval(:,5:end);

% Plot the output voltages from the simulation
idx_load1=find(t_out> t_load1);
idx_load1=idx_load1(1);

% idx_load2=find(t_out> t_load2);
% idx_load2=idx_load2(1);

% Plot settings
fsAxes   = 14;   % Tick labels
fsLabel  = 16;   % Axis labels
fsTitle  = 16;   % Titles
fsLegend = 14;   % Legend
lw = 1.5;        % Line width

% Figure 1 - Voltages
figure;
hold on
plot(t_out, V_out, 'LineWidth', lw);
yline(V_m(1))
yline(V_M(1))
xline(t_load1)
% xline(t_Pload)

plot(t_out(1:idx_load1), ...
     Vstar1.*ones(4,length(t_out(1:idx_load1))), '--r', 'LineWidth', lw)
plot(t_out(idx_load1:end), ...
     Vstar2.*ones(4,length(t_out(idx_load1:end))), '--r', 'LineWidth', lw)
% plot(t_out(idx_load2:end), ...
%      Vstar3.*ones(4,length(t_out(idx_load2:end))), '--r', 'LineWidth', lw)

xlabel('Time (s)', 'FontSize', fsLabel);
ylabel('Output Voltages (V)', 'FontSize', fsLabel);
%ylim([40 55])

lgd = legend('V_1', 'V_2', 'V_3', 'V_4', ...
             'V_m', 'V_M', '', '', 'Theoretical equilibrium', 'Location', 'best');
lgd.FontSize = fsLegend;

ax = gca;
ax.FontSize = fsAxes;

grid on;

%exportgraphics(gcf, fullfile('figure','NonIdeal_V.png'), 'Resolution', 300);

% Figure 2 - Generated currents
figure;
plot(t_out, It_out, 'LineWidth', lw);

xlabel('Time (s)', 'FontSize', fsLabel);
ylabel('Output generated current I_t (A)', 'FontSize', fsLabel);

lgd = legend('I_{t_1}', 'I_{t_2}', 'I_{t_3}', 'I_{t_4}', 'Location', 'best');
lgd.FontSize = fsLegend;

ax = gca;
ax.FontSize = fsAxes;

grid on;

%exportgraphics(gcf, fullfile('figure','NonIdeal_I.png'), 'Resolution', 300);


% figure
% subplot(2,2,1)
% plot(t_out, g_eval)
% title('g')
% xlabel('t')
% ylabel('[V]')
% grid on
% subplot(2,2,2)
% plot(t_out, gdot_eval)
% title('gdot')
% xlabel('t')
% ylabel('[V/s]')
% grid on
% subplot(2,2,3)
% plot(t_out, switching_vect)
% title('switching')
% xlabel('t')
% ylim([-1.2,1.2])
% grid on
% subplot(2,2,4)
% plot(t_out, s_V_eval)
% title('s_V')
% xlabel('t')
% ylabel('[V]')
% grid on