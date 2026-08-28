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
set(groot,'defaultFigureColor','w')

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
t_Pload=12;

slope_I=1000;
slope_P=30000;

% slope_I=20;
% slope_P=500;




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

grad_hu=-inv(A_ss)*B;

grad_geq_u=[-grad_hu];
grad_gineq_u=[zeros(n,n); zeros(n,n)];
grad_g_u=[grad_geq_u; grad_gineq_u];

grad_geq_s=[eye(12)];
grad_gineq_s=[zeros(n), zeros(n), -eye(n);
    zeros(n), zeros(n), eye(n)];
grad_g_s=[grad_geq_s;grad_gineq_s];

grad_g=[grad_g_u, grad_g_s];

% initialized at SS
%u0= 30*ones(4,1);
u0 = 52*ones(4,1);
lambdas0 = zeros(8,1);


% need to initialize y(0)=h(u(0)) !!
V0=48*ones(4,1);
y0=steadyStateMap(u0,V0,Rt,R,Binc,Zl,Pl_0, Il_0,Vc);
x0 = -A_ss\(B*u0);
%x0=zeros(12,1);

active_0=logical([ones(12,1);zeros(8,1)]);

% dwell time
delta_t=0.1;

%% Parameters for fmincon

% Load parameters
param.m = m;
param.n = n;
param.Rt = Rt;
param.R  = R;
param.Zl_inv = inv(Zl);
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
zstar1_=[ustar1;Itstar1; Istar1; Vstar1];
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
zstar2_=[ustar2;Itstar2; Istar2; Vstar2];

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

zstar3_=[ustar3;Itstar3; Istar3; Vstar3];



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
set_param('NL_4n_switched_SSmap', ...
    'SolverType', 'Fixed-step', ...
    'FixedStep', '1e-3');
out=sim("NL_4n_switched_SSmap.slx", "StopTime",num2str(Tend));

% formulation with (I-pinv(grad_g)grad_g)
% set_param('NL_4n_switched_V2', ...
%     'SolverType', 'Fixed-step', ...
%     'FixedStep', '1e-3');
% out=sim("NL_4n_switched_V2.slx", "StopTime",num2str(Tend));

y_out=out.y_out.Data;
y_out=squeeze(y_out)';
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
GperpGradPhi_out=squeeze(out.GperpGradPhi_out.Data)';
grad_g_out=out.grad_g_out.Data;

switching_vect=-switching_eval(:,1:4)+switching_eval(:,5:end);

% Plot the output voltages from the simulation
idx_load1=find(t_out> t_Iload);
idx_load1=idx_load1(1);

idx_load2=find(t_out> t_Pload);
idx_load2=idx_load2(1);

% Plot settings
fsAxes   = 14;   % Tick labels
fsLabel  = 16;   % x/y labels
fsTitle  = 16;   % Titles
fsLegend = 14;   % Legends
lw = 1.5;        % Line width

% Figure 1 - Voltages
figure;
hold on
plot(t_out, V_out, 'LineWidth', lw);
yline(V_m(1))
yline(V_M(1))
plot(t_out(1:idx_load1), ...
    Vstar1.*ones(4,length(t_out(1:idx_load1))), '--r', 'LineWidth', lw)
plot(t_out(idx_load1:idx_load2), ...
     Vstar2.*ones(4,length(t_out(idx_load1:idx_load2))), '--r', 'LineWidth', lw)
plot(t_out(idx_load2:end), ...
     Vstar3.*ones(4,length(t_out(idx_load2:end))), '--r', 'LineWidth', lw)

xline(t_Iload)
xline(t_Pload)
%ylim([V_m(1)-0.5, V_M(1)+0.5]);
%plot(t_out, Vstar1.*ones(4,length(t_out)), '--r', 'LineWidth', lw)

xlabel('Time (s)', 'FontSize', fsLabel);
ylabel('Output Voltages (V)', 'FontSize', fsLabel);

lgd = legend('V_1', 'V_2', 'V_3', 'V_4', ...
             'V_m', 'V_M', '', '', 'Theoretical equilibrium', 'Location', 'best');
lgd.FontSize = fsLegend;

ax = gca;
ax.FontSize = fsAxes;

grid on;

exportgraphics(gcf, fullfile('figure','Ideal_dist_V.png'), 'Resolution', 300);
%save(fullfile('switched_controller/Datas', 'V_out_ideal'), 'V_out');
%save(fullfile('switched_controller/Datas', 't_out'), 't_out');



% Figure 2 - Generated currents
figure
plot(t_out, It_out, 'LineWidth', lw);

xlabel('Time (s)', 'FontSize', fsLabel);
ylabel('Output generated current I_t (A)', 'FontSize', fsLabel);

lgd = legend('I_{t_1}', 'I_{t_2}', 'I_{t_3}', 'I_{t_4}', 'Location', 'best');
lgd.FontSize = fsLegend;

ax = gca;
ax.FontSize = fsAxes;

grid on;

exportgraphics(gcf, fullfile('figure','Ideal_dist_I.png'), 'Resolution', 300);



% Figure 3 - Switching variables
figure

subplot(2,2,1)
plot(t_out, g_eval, 'LineWidth', lw)
title('g', 'FontSize', fsTitle)
xlabel('t', 'FontSize', fsLabel)
ylabel('[V]', 'FontSize', fsLabel)
set(gca,'FontSize',fsAxes)
grid on

subplot(2,2,2)
plot(t_out, gdot_eval, 'LineWidth', lw)
title('gdot', 'FontSize', fsTitle)
xlabel('t', 'FontSize', fsLabel)
ylabel('[V/s]', 'FontSize', fsLabel)
set(gca,'FontSize',fsAxes)
grid on

subplot(2,2,3)
plot(t_out, switching_vect, 'LineWidth', lw)
title('Switching', 'FontSize', fsTitle)
ylim([-1.2,1.2])
xlabel('t', 'FontSize', fsLabel)
set(gca,'FontSize',fsAxes)
grid on

subplot(2,2,4)
plot(t_out, s_V_eval, 'LineWidth', lw)
title('s_V', 'FontSize', fsTitle)
xlabel('t', 'FontSize', fsLabel)
ylabel('[V]', 'FontSize', fsLabel)
set(gca,'FontSize',fsAxes)
grid on


% Figure 4 - Switching signal of each node
figure

subplot(4,1,1)
plot(t_out, switching_vect(:,1), 'LineWidth', lw)
ylabel('Node 1', 'FontSize', fsLabel)
ylim([-1.2,1.2])
set(gca,'FontSize',fsAxes)
grid on

subplot(4,1,2)
plot(t_out, switching_vect(:,2), 'LineWidth', lw)
ylabel('Node 2', 'FontSize', fsLabel)
ylim([-1.2,1.2])
set(gca,'FontSize',fsAxes)
grid on

subplot(4,1,3)
plot(t_out, switching_vect(:,3), 'LineWidth', lw)
ylabel('Node 3', 'FontSize', fsLabel)
ylim([-1.2,1.2])
set(gca,'FontSize',fsAxes)
grid on

subplot(4,1,4)
plot(t_out, switching_vect(:,4), 'LineWidth', lw)
ylabel('Node 4', 'FontSize', fsLabel)
xlabel('Time [s]', 'FontSize', fsLabel)
ylim([-1.2,1.2])
set(gca,'FontSize',fsAxes)
grid on


% Figure 5 - Auxiliary variable s_V
figure
plot(t_out, s_V_eval, 'LineWidth', lw)
yline(V_m(1))
yline(V_M(1))

xlabel('Time [s]', 'FontSize', fsLabel)
ylabel('s_V [V]', 'FontSize', fsLabel)

lgd = legend('s_{V_1}', 's_{V_2}', 's_{V_3}', 's_{V_4}', ...
             'V_m', 'V_M');
lgd.FontSize = fsLegend;

ax = gca;
ax.FontSize = fsAxes;

grid on;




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

    % Compute steady-state map
    hu(k,:) = steadyStateMap(u,Vguess,Rt,R,Binc,Zl,Pl, Il_add,Vc)';

    % Warm start next iteration
    Vguess = hu(k,end-length(Vc)+1:end)';

    % Error
    e(k,:) = y_out(k,:) - hu(k,:);
    e_norm(k)=norm(e(k,:));

    geq_out(k,:)=s_out(k,:)-hu(k,:);
    geq_out_norm(k)=norm(geq_out(k,:));

end


subplot(2,1,1)
plot(t_out, e_norm, 'LineWidth', lw)
xlabel('Time [s]', 'FontSize', fsLabel)
ylabel('||e||', 'FontSize', fsLabel)
ylim([-1,1])
set(gca,'FontSize',fsAxes)
grid on

subplot(2,1,2)
plot(t_out, geq_out_norm, 'LineWidth', lw)
xlabel('Time [s]', 'FontSize', fsLabel)
ylabel('||g_{eq}||', 'FontSize', fsLabel)
%ylim([-1,1])
set(gca,'FontSize',fsAxes)
grid on

exportgraphics(gcf, fullfile('figure','Ideal_dist_e.png'), 'Resolution', 300);



%% Verify A7:
% 
% % evaluate PHI:
% z_out=[u_out,s_out];
% phi_eval=Phi_eval(z_out,eps1, eps2, eps3, Binc, W, V_ref_vect);
% 
% % evaluate PHI_star
% idx5s=find(t_out<5);
% idx5s=idx5s(end);
% 
% idx12s=find(t_out<12);
% idx12s=idx12s(end);
% 
% z_star_eval=[zstar1_'.*ones(idx5s, 16);
%     zstar2_'.*ones(idx12s - idx5s, 16);
%     zstar3_'.*ones(N_- idx12s, 16)];
% 
% phi_star_eval=Phi_eval(z_star_eval,eps1, eps2, eps3, Binc, W, V_ref_vect);
% 
% GperpGradPhi_out_norm=zeros(N_,1);
% for i=1:N_
%  GperpGradPhi_out_norm(i)=norm(GperpGradPhi_out(i,:));
% end
% 
% C_gp_test=(phi_eval'-phi_star_eval')./(geq_out_norm.^2+GperpGradPhi_out_norm.^2);
% 
% figure
% plot(phi_eval-phi_star_eval)
% legend('phi_eval-phi_star_eval')
% grid on
% 
% figure
% plot(t_out, C_gp_test)
% legend('C_gp_test')
% grid on
% 



%% verify A1
% pseudoinv_g_norm=zeros(N_,1);
% 
% for i=1:N_
%     pseudoinv_g_norm(i)=norm(grad_g_out(:,:,i)' / (grad_g_out(:,:,i) * grad_g_out(:,:,i)'));
% end