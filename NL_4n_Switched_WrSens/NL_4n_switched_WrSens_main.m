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
Il = [5;15;75;10];
t_Iload=5; % Load added at 5 seconde

Pl_0=[400,200,200,600]';
Pl=[400,200,2300,600]';
t_Pload=10;

Zl_0=diag([4.5 5.5 4.8 6]);
Zl=diag([10 5.5 12 6]);
t_Zload=15;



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
A33_ss = -inv(Ct)*inv(Zl);
A33=zeros(n,m);

A = [
    A11 A12 A13;
    A21 A22 A23;
    A31 A32 A33
];
A_ss = [
    A11 A12 A13;
    A21 A22 A23;
    A31 A32 A33_ss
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

Tend = 20;
dt   = 1e-4;

t = 0:dt:Tend;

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

Vc=0.1*[5,5,5,5]';
GLp = diag(Pl ./ (Vc.^2));

% initialized at SS
u0 = 52*ones(4,1);
V0=48*ones(4,1);
y0=steadyStateMap(u0,V0,Rt,R,Binc,Zl,Pl_0, Il_0,Vc);
lambdas0 = zeros(8,1);
x0 = -A_ss\(B*u0 );
%x0=zeros(12,1);

active_0=logical([ones(12,1);zeros(8,1)]);

% dwell time
delta_t=0.1;

% disturbances on sensitivity:
d1=0;
%d2=1;

%% Parameters for fmincon

% Load parameters
param.m = m;
param.n = n;
param.Rt = Rt;
param.R  = R;
param.Zl_inv = inv(Zl_0);
param.Il     = Il;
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
% 2_____________________________________________
param.Il     = Il;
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
% 3_____________________________________________
param.Il     = Il;
param.Pl     = Pl;
lb = [-inf(m,1); V_m];
ub = [ inf(m,1); V_M];
z0 = [u0; x0(9:12)];
options = optimoptions('fmincon',...
                       'Algorithm','sqp',...
                       'Display','iter');
zstar3 = fmincon( ...
    @(z) cost_function(z,param), ...
    z0, ...
    [],[],[],[], ...
    lb, ...
    ub, ...
    @(z) equilibrium_constraints(z,param), ...
    options);

ustar3 = zstar3(1:m);
Vstar3 = zstar3(m+1:end);
Itstar3 = Rt\(ustar3 - Vstar3);
Istar3  = -R\(Binc'*Vstar3);
%4______________________________________________
param.Il     = Il;
param.Pl     = Pl;
param.Zl_inv = inv(Zl);
lb = [-inf(m,1); V_m];
ub = [ inf(m,1); V_M];
z0 = [u0; x0(9:12)];
options = optimoptions('fmincon',...
                       'Algorithm','sqp',...
                       'Display','iter');
zstar4 = fmincon( ...
    @(z) cost_function(z,param), ...
    z0, ...
    [],[],[],[], ...
    lb, ...
    ub, ...
    @(z) equilibrium_constraints(z,param), ...
    options);

ustar4 = zstar4(1:m);
Vstar4 = zstar4(m+1:end);
Itstar4 = Rt\(ustar4 - Vstar4);
Istar4  = -R\(Binc'*Vstar4);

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
% Simulink Simulation
% formulation with Gperp'Gperp
set_param('NL_4n_switched_WrSens', ...
    'SolverType', 'Fixed-step', ...
    'FixedStep', '1e-3');
out=sim("NL_4n_switched_WrSens.slx", "StopTime",num2str(Tend));

y_out=out.y_out.Data;
y_out=squeeze(y_out);
V_out=out.V_out.Data;
It_out=out.It_out.Data;
t_out=out.tout;
g_eval=out.g.Data;
gdot_eval=out.gdot.Data;
switching_eval=out.switching.Data;
s_out=out.s_out.Data;
s_V_eval=out.s_V.Data;
u_out=out.u_out.Data;
Pl_out=out.Pl_out.Data;
Il_out=out.Il_out.Data;
Zl_out=out.Zl_out.Data;
GperpGradPhi_out=squeeze(out.GperpGradPhi_out.Data)';
grad_g_out=out.grad_g_out.Data;

switching_vect=-switching_eval(:,1:4)+switching_eval(:,5:end);

% Plot the output voltages from the simulation
idx_load1=find(t_out> t_Iload);
idx_load1=idx_load1(1);

idx_load2=find(t_out> t_Pload);
idx_load2=idx_load2(1);

idx_load3=find(t_out> t_Zload);
idx_load3=idx_load3(1);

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
xline(t_Iload)
xline(t_Pload)

plot(t_out(1:idx_load1), ...
     Vstar1.*ones(4,length(t_out(1:idx_load1))), '--r', 'LineWidth', lw)
plot(t_out(idx_load1:idx_load2), ...
     Vstar2.*ones(4,length(t_out(idx_load1:idx_load2))), '--r', 'LineWidth', lw)
plot(t_out(idx_load2:idx_load3), ...
     Vstar3.*ones(4,length(t_out(idx_load2:idx_load3))), '--r', 'LineWidth', lw)
plot(t_out(idx_load3:end), ...
     Vstar4.*ones(4,length(t_out(idx_load3:end))), '--r', 'LineWidth', lw)

xlabel('Time (s)', 'FontSize', fsLabel);
ylabel('Output Voltages (V)', 'FontSize', fsLabel);
%ylim([40 55])

lgd = legend('V_1', 'V_2', 'V_3', 'V_4', ...
             'V_m', 'V_M', '', '', 'Theoretical equilibrium', 'Location', 'best');
lgd.FontSize = fsLegend;

ax = gca;
ax.FontSize = fsAxes;

grid on;

%exportgraphics(gcf, fullfile('figure','WrongSens_withFeedback_d_V.png'), 'Resolution', 300);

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

%exportgraphics(gcf, fullfile('figure','WrongSens_withFeedback_d_I.png'), 'Resolution', 300);


%% Compute h(u) and error y-h(u)

N_ = size(u_out,1);

ny_ = size(y_out,2);

hu = zeros(N_,ny_);
e  = zeros(N_,ny_);
e_norm = zeros(N_,1);

geq_out=zeros(N_, ny_);
geq_out_norm= zeros(N_,1);

% Initial guess for first call
Vguess = 50*ones(4,1);

for k = 1:N_

    % Current input and load
    u  = u_out(k,:)';
    Pl = Pl_out(k,:)';
    Il_add=Il_out(k,:);
    Zl_act=Zl_out(:,:,k);

    % Compute steady-state map
    hu(k,:) = steadyStateMap(u,Vguess,Rt,R,Binc,Zl_act,Pl, Il_add,Vc)';

    % Warm start next iteration
    Vguess = hu(k,end-length(Vc)+1:end)';

    % Error
    e(k,:) = y_out(k,:) - hu(k,:);
    e_norm(k)=norm(e(k,:));

    geq_out(k,:)=s_out(k,:)-hu(k,:);
    geq_out_norm(k)=norm(geq_out(k,:));

end


figure
subplot(2,1,1)
plot(t_out, e_norm, 'LineWidth', lw)
xlabel('Time [s]', 'FontSize', fsLabel)
ylabel('||e||', 'FontSize', fsLabel)
set(gca,'FontSize',fsAxes)
grid on

subplot(2,1,2)
plot(t_out, geq_out_norm, 'LineWidth', lw)
xlabel('Time [s]', 'FontSize', fsLabel)
ylabel('||g_{eq}||', 'FontSize', fsLabel)
set(gca,'FontSize',fsAxes)
grid on

%exportgraphics(gcf, fullfile('figure','WrongSens_withFeedback_d_e.png'), 'Resolution', 300);

