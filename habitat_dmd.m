

%% TUMOR HABITAT DYNAMIC MODE DECOMPOSITION  
function [S_tumor, S_edema,Xdmd_tumor,Xdmd_edema,omega_tumor,omega_edema,power_edema,power_tumor,t,eigs_tumor,eigs_edema] = habitat_dmd(subID)

[CE_time,Edema_time] = habitat_load(subID);
%% Singular Value Decomposition 
% U & V can be thought of as correlation matrix of X and X transpose
%SVD of Contrast and Necrosis 

X_tumor = CE_time(:,1:end-1);
[U_tumor,S_tumor,V_tumor] = svd(X_tumor,'econ');

% SVD of edema Tumor 
X_edema = Edema_time(:,1:end-1);
[U_edema,S_edema,V_edema] = svd(X_edema,'econ');


%% Plot SVD
semilogy(abs(diag(S_tumor)),LineWidth=3,Color='red',DisplayName='Tumor') 
hold on 
semilogy(abs(diag(S_edema)),LineWidth=3,Color='blue',DisplayName='edema')
xlabel('Singular Value')
ylabel('Magnitude')
title('Singular Value Decomposition')
legend
hold off
%% DMD Parameters  
dt = 2.2; % TR 
nstacks = 20; %Stack Data so n>>>m 
r = 25;  % Sets the rank of the DMD Approximation. Truncate at 25 modes.  

%Stack Tumor 
if nstacks > 1
    Xaug_tumor = [];
    for st = 1:nstacks
        Xaug_tumor = [Xaug_tumor; X_tumor(:, st:end-nstacks+st)];
    end
    X1_tumor = Xaug_tumor(:, 1:end-1);
    X2_tumor = Xaug_tumor(:, 2:end);
else
    X1_tumor = X_tumor(:, 1:end-1);
    X2_tumor = X_tumor(:, 2:end);
end
m_tumor = size(X1_tumor, 2);

%Stack edema Tumor 
if nstacks > 1
    Xaug_edema = [];
    for st = 1:nstacks
        Xaug_edema = [Xaug_edema; X_edema(:, st:end-nstacks+st)];
    end
    X1_edema = Xaug_edema(:, 1:end-1);
    X2_edema = Xaug_edema(:, 2:end);
else
    X1_edema = X_edema(:, 1:end-1);
    X2_edema = X_edema(:, 2:end);
end
m_edema = size(X1_edema, 2);
%%  Compute DMD Tumor (Phi are eigenvectors)
[U_tumor,S_tumor,V_tumor] = svd(X1_tumor,'econ');

% Truncate Matrices
U_tumor = U_tumor(:,1:r);
S_tumor = S_tumor(1:r,1:r);
V_tumor = V_tumor(:,1:r);

% Compute Atilde is Linear Model of mode evolution in time 
Atilde_tumor = U_tumor'*X2_tumor*V_tumor*inv(S_tumor);
[W_tumor,eigs_tumor] = eig(Atilde_tumor);

% PHi is the reconstructed DMD eigenvector 
Phi_tumor = X2_tumor*V_tumor*inv(S_tumor)*W_tumor;
lambda_tumor = diag(eigs_tumor);
omega_tumor = log(lambda_tumor)/dt/2/pi;
%%  Compute DMD edema (Phi are eigenvectors)
[U_edema,S_edema,V_edema] = svd(X1_edema,'econ');

% Truncate Matrices
U_edema = U_edema(:,1:r);
S_edema = S_edema(1:r,1:r);
V_edema = V_edema(:,1:r);

% Compute Atilde Linear Model of mode evolution in time 
Atilde_edema = U_edema'*X2_edema*V_edema*inv(S_edema);
[W_edema,eigs_edema] = eig(Atilde_edema);

% PHi is the reconstructed DMD eigenvector 
Phi_edema = X2_edema*V_edema*inv(S_edema)*W_edema;
lambda_edema = diag(eigs_edema);
omega_edema = log(lambda_edema)/dt/2/pi;


%% Tumor DMD reconstructions
x1_tumor = X1_tumor(:, 1);
b_tumor = Phi_tumor\x1_tumor;
power_tumor = abs(b_tumor)*2/sqrt(nstacks);

time_dynamics_tumor = zeros(r, m_tumor);
t = (1:m_tumor)/1;
for iter = 1:m_tumor
    time_dynamics_tumor(:,iter) = (b_tumor.*exp(omega_tumor*t(iter)));
end
Xdmd_tumor = Phi_tumor * time_dynamics_tumor;
%% edema DMD reconstructions
x1_edema = X1_edema(:, 1);
b_edema = Phi_edema\x1_edema;
power_edema = abs(b_edema)*2/sqrt(nstacks);

time_dynamics_edema = zeros(r, m_edema);
t = (1:m_edema)/1;
for iter = 1:m_edema
    time_dynamics_edema(:,iter) = (b_edema.*exp(omega_edema*t(iter)));
end
Xdmd_edema = Phi_edema * time_dynamics_edema;
%% Calculate errors
% frob_edema = norm(X1_edema-Xdmd_edema,'fro');
% frob = norm(X1_edema,'fro');
% frob_dmd = frob_edema/frob;

