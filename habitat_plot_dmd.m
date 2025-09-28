function habitat_plot_dmd(subID)

[S_tumor, S_edema,Xdmd_tumor,Xdmd_edema,omega_tumor,omega_edema,power_edema,power_tumor,t,eigs_tumor,eigs_edema] = habitat_dmd(subID);
%%  Plot Truncated DMD Modes Values 
figure
semilogy(diag(S_tumor),LineWidth=3,Color='red',DisplayName='Tumor')
hold on 
semilogy(diag(S_edema),LineWidth=3,Color='blue',DisplayName='edema')
xlabel('Mode')
ylabel('Eigenvalue')
title('DMD Mode Eigenvalues')
legend
hold off
%% Plot Time Dynamics Tumor 
figure
plot(t,real(Xdmd_tumor(1:12,:)),'r--',DisplayName='Tumor')
hold on 
plot(t,real(Xdmd_edema(1:12,:)),'b--',DisplayName='edema')
xlabel('Time')
ylabel('Amplitude')
title('Modal Time Dynamics')
hold off
%% Plot Power Spectrums
figure
stem(abs(imag(omega_tumor)),power_tumor,'r','filled')
hold on
stem(abs(imag(omega_edema)),power_edema,'b','filled')
title('DMD Spectral Comparison')
xlabel('Frequency');
ylabel('Power');
legend('Tumor','edema')
set(gcf,'Position',[100 100 500 200])
set(gcf,'PaperPositionMode','auto')
hold off
%%  Plot DMD Complex Spectrum
figure
theta = (0:1:100)*2*pi/100;
plot(cos(theta),sin(theta),'k--',DisplayName='Unit Circle') % plot unit circle
hold on, grid on
scatter(real(diag(eigs_tumor)),imag(diag(eigs_tumor)),'ok','filled','MarkerEdgeColor','r',...
'MarkerFaceColor','r', 'DisplayName','Tumor')
scatter(real(diag(eigs_edema)),imag(diag(eigs_edema)),'ok','MarkerEdgeColor','b',...
'MarkerFaceColor','b','DisplayName','edema') 
axis([-1.1 1.1 -1.1 1.1]);
title('Homotopic Analysis of Dynamic Mode Eigenvalues in Glioblastoma')
xlabel('Re $\hat{\lambda}$','Interpreter','latex')
ylabel('Im $\hat{\lambda}$','Interpreter','latex')
legend
hold off

