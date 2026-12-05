function [] = PLT1(ITER,TS_VAR,Bl,Re,Le,Mms,Cmc,Rmc,Sd,Fs,f,NN,ZE,Phase_ZE,V,I,WE,Phase_WE,PZAMdB,Phase_PZAM,WA,...
    Phase_WA,Efficiency,Phase_Efficiency,U0,V_U0,X_U0V,ka,PZAM_1m_dB,Phase_PZAM_1m,theta_idx,theta)
% TS_VAR: 
%        0: Fuentes Iguales
%        1: Variando todos los Ts
%        2: Variando Bl
%        3: Variando Re
%        4: Variando Mms
%        5: Variando Cmc
%        6: Variando Rmc

% TS = {'Equal Thiele Small','All its Thiele Small Differents','Different Bl','Different Re','Different Mms','Different Cmc','Different Rmc'};
TS = {'Bl','Re','Mmd','Cmc','Fs','Cmc','Rmc'};
% TS_Matrix_Mean = (TS_Matrix_Mean.*TS_Matrix_Std);

close all;
STR_ITER = num2str(ITER);

Xplot=100;
Yplot=70;
width=1200;
height=600;

% FASE Y MAGNITUD DE LA IMPEDANCIA ELECTRICA DEL ALTAVOZ

figure(1)
subplot(211)
semilogx(f,abs(ZE(1,:)),'k--','LineWidth',2)
hold on
semilogx(f,abs(ZE(2:end,:)))

% txt = append(TS,string(round(TS_Matrix_Mean(TS_VAR,:),3)));
% text(2900,(max(max(abs(ZE(:,:))))/2)+2.5,'Mean: ','fontweight','bold')
% text(2900,max(max(abs(ZE(:,:))))/2,txt)

xline(100,'k--','LineWidth',1.2);
xline(20000,'k--','LineWidth',1.2);
title('Phase and Magnitude Diagram of the Electrical Impedance','Fontname','Times','FontSize', 14)
ylabel('Electrical Impedance [(\Omega)]','Fontname','Times','FontSize', 13,'fontweight','bold')
ldg = legend(['Reference' string(NN(2:end))]);
title(ldg,'Source')
axis('tight')
grid on
hold off

subplot(212)
semilogx(f,Phase_ZE(1,:),'k--','LineWidth',2)
hold on
semilogx(f,Phase_ZE(2:end,:))
xline(100,'k--','LineWidth',1.2);
xline(20000,'k--','LineWidth',1.2);
xlabel('Frequency [Hz]','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Phase [Deg]','Fontname','Times','FontSize', 13,'fontweight','bold')
ldg = legend(['Reference' string(NN(2:end))]);
title(ldg,'Source')
axis('tight')
grid on
hold off
set(gcf,'position',[Xplot,Yplot,width,height])

% FASE Y MAGNITUD DE LA PRESION EN LA BOCA DE LA LINEA DE TRANSMICION

figure(2)
subplot 311
semilogx(f,PZAM_1m_dB(1,:),'k--','LineWidth',1.5)
hold on
semilogx(f,PZAM_1m_dB(2:end,:),'LineWidth',1.1)
xline(100,'k--','LineWidth',1.2);
xline(20000,'k--','LineWidth',1.2);
% title({'Frequency Response','Magnitude and Phase'},'Fontname','Times','FontSize', 14)
title({'Frequency Response'...
        ,['r = 1','m'...
        ,' , ',' \theta = ',num2str(theta(theta_idx),2),'°']}...
        ,'FontName','Times New Roman','FontSize', 13)
ylabel(' SPL [dB] ','Fontname','Times','FontSize', 13,'fontweight','bold')
ylim([min(min(PZAM_1m_dB(:,:)))-3 max(max(PZAM_1m_dB(:,:)))+3])
xlim([min(f) max(f)])
ldg = legend(['Reference' string(NN(2:end))],'NumColumns',2,'Location','northwest');
title(ldg,'Source')
% axis('tight')
grid on
hold off

subplot 312
semilogx(f,Phase_PZAM_1m(1,:),'k--','LineWidth',1.5)
hold on
semilogx(f,Phase_PZAM_1m(2:end,:))
xline(100,'k--','LineWidth',1.2);
xline(20000,'k--','LineWidth',1.2);
% xlabel('Frequency [Hz]','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Phase [Deg]','Fontname','Times','FontSize', 13,'fontweight','bold')
ldg = legend(['Reference' string(NN(2:end))],'NumColumns',2,'Location','northwest');
title(ldg,'Source')
axis('tight')
grid on
hold off

subplot 313
semilogx(f,Phase_PZAM_1m(1,:)-Phase_PZAM_1m(1,:),'k--','LineWidth',1.5)
hold on
semilogx(f,Phase_PZAM_1m(1,:)-Phase_PZAM_1m(2:end,:),'LineWidth',1.1)
xline(100,'k--','LineWidth',1.2);
xline(20000,'k--','LineWidth',1.2);
xlabel('Frequency [Hz]','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Phase Difference [Deg]','Fontname','Times','FontSize', 13,'fontweight','bold')
ldg = legend(['Reference' string(NN(2:end))],'NumColumns',2,'Location','northeast');
title(ldg,'Source')
grid on, axis tight
set(gcf,'position',[Xplot-95,Yplot-50,width+200,height+60])
% set(gcf,'position',[Xplot,Yplot,width,height])

% VARIABLES ELECTRICAS

figure(3)

subplot(311)
semilogx(f,abs(V))
title('Electrical Variables','Fontname','Times','FontSize', 12,'fontweight','bold')
ylabel('Voltage [V]','Fontname','Times','FontSize', 13,'fontweight','bold')
legend('All Sources')
axis('tight'),grid on

subplot(312)
semilogx(f,abs(I(1,:)),'k--','LineWidth',2)
hold on
semilogx(f,abs(I(2:end,:)))
xline(100,'k--','LineWidth',1.2);
xline(20000,'k--','LineWidth',1.2);
ldg = legend(['Reference' string(NN(2:end))],'NumColumns',2);
title(ldg,'Source')
ylabel('Current [A]','Fontname','Times','FontSize', 13,'fontweight','bold')
axis('tight'),grid on
hold off

subplot(313)
semilogx(f,abs(ZE(1,:)),'k--','LineWidth',2)
hold on
semilogx(f,abs(ZE(2:end,:)))
xline(100,'k--','LineWidth',1.2);
xline(20000,'k--','LineWidth',1.2);
ylabel('Impedance [\Omega]','Fontname','Times','FontSize', 13,'fontweight','bold')
ldg = legend(['Reference' string(NN(2:end))],'NumColumns',2);
title(ldg,'Source')
axis('tight'),grid on
hold off
set(gcf,'position',[Xplot,Yplot,width,height])

% Eficiecia 

figure(4)

% subplot(321)
subplot(311)
semilogx(f,abs(WE(1,:)),'k--','LineWidth',2)
hold on
semilogx(f,abs(WE(2:end,:)))
xline(100,'k--','LineWidth',1.2);
xline(20000,'k--','LineWidth',1.2);
title('Spectrum Magnitude','Fontname','Times','FontSize', 12,'fontweight','bold')
ylabel('Electric Power [W]','Fontname','Times','FontSize', 13,'fontweight','bold')
ldg = legend(['Reference' string(NN(2:end))],'NumColumns',2);
title(ldg,'Source')
axis('tight'),grid on
hold off

% subplot(322)
% semilogx(f,Phase_WE(1,:),'k--','LineWidth',2)
% hold on
% semilogx(f,Phase_WE(2:end,:))
% xline(100,'k--','LineWidth',1.2);
% xline(3865,'k--','LineWidth',1.2);
% title('Phase [Deg]','Fontname','Times','FontSize', 12,'fontweight','bold')
% ldg = legend(['Reference' string(NN(2:end))],'NumColumns',2);
% title(ldg,'Source')
% axis('tight'),grid on
% hold off

% subplot(323)
subplot(312)
semilogx(f,abs(WA(1,:)),'k--','LineWidth',2)
hold on
semilogx(f,abs(WA(2:end,:)))
xline(100,'k--','LineWidth',1.2);
xline(20000,'k--','LineWidth',1.2);
ylabel('Acoustic Power [W]','Fontname','Times','FontSize', 13,'fontweight','bold')
ldg = legend(['Reference' string(NN(2:end))],'NumColumns',2);
title(ldg,'Source')
axis('tight'),grid on
hold off

% subplot(324)
% semilogx(f,Phase_WA(1,:),'k--','LineWidth',2)
% hold on
% semilogx(f,Phase_WA(2:end,:))
% xline(100,'k--','LineWidth',1.2);
% xline(3865,'k--','LineWidth',1.2);
% ldg = legend(['Reference' string(NN(2:end))],'NumColumns',2);
% title(ldg,'Source')
% axis('tight'),grid on
% hold off

% subplot(325)
subplot(313)
semilogx(f,abs(Efficiency(1,:)),'k--','LineWidth',2)
hold on
semilogx(f,abs(Efficiency(2:end,:)))
xline(100,'k--','LineWidth',1.2);
xline(20000,'k--','LineWidth',1.2);
axis tight, grid on
xlabel('Frequency [Hz]','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Efficiency','Fontname','Times','FontSize', 13,'fontweight','bold')
ldg = legend(['Reference' string(NN(2:end))],'NumColumns',2);
title(ldg,'Source')
axis('tight'),grid on
hold off

% subplot(326)
% semilogx(f,Phase_Efficiency(1,:),'k--','LineWidth',2)
% hold on
% semilogx(f,Phase_Efficiency(2:end,:))
% xline(100,'k--','LineWidth',1.2);
% xline(3865,'k--','LineWidth',1.2);
% axis tight, grid on
% xlabel('Frequency [Hz]','Fontname','Times','FontSize', 13,'fontweight','bold')
% ldg = legend(['Reference' string(NN(2:end))],'NumColumns',2);
% title(ldg,'Source')
% axis('tight'),grid on
% hold off

set(gcf,'position',[Xplot,Yplot,width,height])

figure(5)

subplot(211)
semilogx(f,abs(U0(1,:)),'k--','LineWidth',2)
hold on
semilogx(f,abs(U0(2:end,:)))
xline(100,'k--','LineWidth',1.2);
xline(20000,'k--','LineWidth',1.2);
title('Spectrum Magnitude','Fontname','Times','FontSize', 12,'fontweight','bold')
ylabel('Particle velocity [m/s]','Fontname','Times','FontSize', 13,'fontweight','bold')
ldg = legend(['Reference' string(NN(2:end))],'NumColumns',2,'Location','northeast');
title(ldg,'Source')
axis tight,grid on
hold off

subplot(212)
semilogx(f,abs(X_U0V(1,:))*1000,'k--','LineWidth',2)
hold on
semilogx(f,abs(X_U0V(2:end,:))*1000)
xline(100,'k--','LineWidth',1.2);
xline(20000,'k--','LineWidth',1.2);
yline(1,'r--','LineWidth',1.2)
ylabel('Displacement [mm]','Fontname','Times','FontSize', 13,'fontweight','bold')

xlabel('Frequency [Hz]','Fontname','Times','FontSize', 13,'fontweight','bold')
ldg = legend(['Reference' string(NN(2:end))],'NumColumns',2,'Location','northeast');
title(ldg,'Source')
axis tight,grid on
hold off
set(gcf,'position',[Xplot,Yplot,width,height])

if TS_VAR == 1
    
    writematrix([TS;string([Bl Re Mms Cmc Fs Cmc Rmc])],append(append('Equal Sources\',STR_ITER),'\Thiele_Small_Parameters.xlsx'))
    
    saveas(figure(1),append(append('Equal Sources\',STR_ITER),'\Ref_ZE.png'))
    saveas(figure(2),append(append('Equal Sources\',STR_ITER),'\Ref_FR_Mouth_Propagated.png'))
    saveas(figure(3),append(append('Equal Sources\',STR_ITER),'\Ref_Electrical_Variables.png'))
    saveas(figure(4),append(append('Equal Sources\',STR_ITER),'\Ref_Eff.png'))
    saveas(figure(5),append(append('Equal Sources\',STR_ITER),'\Ref_ParticleVelocity_And_Displacement.png'))   
    
elseif TS_VAR == 2
    

    writematrix([TS;string([Bl Re Mms Cmc Fs Cmc Rmc])],append(append('Different Sources ALL\',STR_ITER),'\Thiele_Small_Parameters.xlsx'))

    saveas(figure(1),append(append('Different Sources ALL\',STR_ITER),'\All_ZE.png'))
    saveas(figure(2),append(append('Different Sources ALL\',STR_ITER),'\All_FR_Mouth_Propagated.png'))
    saveas(figure(3),append(append('Different Sources ALL\',STR_ITER),'\All_Electrical_Variables.png'))
    saveas(figure(4),append(append('Different Sources ALL\',STR_ITER),'\All_Eff.png'))
    saveas(figure(5),append(append('Different Sources ALL\',STR_ITER),'\All_ParticleVelocity_And_Displacement.png'))   
    
elseif TS_VAR == 3
    
    writematrix([TS;string([Bl Re Mms Cmc Fs Cmc Rmc])],append(append('Different Sources Bl\',STR_ITER),'\Thiele_Small_Parameters.xlsx'))
    
    saveas(figure(1),append(append('Different Sources Bl\',STR_ITER),'\Bl_ZE.png'))
    saveas(figure(2),append(append('Different Sources Bl\',STR_ITER),'\Bl_FR_Mouth_Propagated.png'))
    saveas(figure(3),append(append('Different Sources Bl\',STR_ITER),'\Bl_Electrical_Variables.png'))
    saveas(figure(4),append(append('Different Sources Bl\',STR_ITER),'\Bl_Eff.png'))
    saveas(figure(5),append(append('Different Sources Bl\',STR_ITER),'\Bl_ParticleVelocity_And_Displacement.png')) 
    
    
elseif TS_VAR == 4
    
    writematrix([TS;string([Bl Re Mms Cmc Fs Cmc Rmc])],append(append('Different Sources Re\',STR_ITER),'\Thiele_Small_Parameters.xlsx'))

    saveas(figure(1),append(append('Different Sources Re\',STR_ITER),'\Re_ZE.png'))
    saveas(figure(2),append(append('Different Sources Re\',STR_ITER),'\Re_FR_Mouth_Propagated.png'))
    saveas(figure(3),append(append('Different Sources Re\',STR_ITER),'\Re_Electrical_Variables.png'))
    saveas(figure(4),append(append('Different Sources Re\',STR_ITER),'\Re_Eff.png'))
    saveas(figure(5),append(append('Different Sources Re\',STR_ITER),'\Re_ParticleVelocity_And_Displacement.png')) 
    
elseif TS_VAR == 5
    
    writematrix([TS;string([Bl Re Mms Cmc Fs Cmc Rmc])],append(append('Different Sources Mms\',STR_ITER),'\Thiele_Small_Parameters.xlsx'))

    saveas(figure(1),append(append('Different Sources Mms\',STR_ITER),'\Mmd_ZE.png'))
    saveas(figure(2),append(append('Different Sources Mms\',STR_ITER),'\Mmd_FR_Mouth_Propagated.png'))
    saveas(figure(3),append(append('Different Sources Mms\',STR_ITER),'\Mmd_Electrical_Variables.png'))
    saveas(figure(4),append(append('Different Sources Mms\',STR_ITER),'\Mmd_Eff.png'))
    saveas(figure(5),append(append('Different Sources Mms\',STR_ITER),'\Mmd_ParticleVelocity_And_Displacement.png')) 

elseif TS_VAR == 6
    
    writematrix([TS;string([Bl Re Mms Cmc Fs Cmc Rmc])],append(append('Different Sources Cmc\',STR_ITER),'\Thiele_Small_Parameters.xlsx'))

    saveas(figure(1),append(append('Different Sources Cmc\',STR_ITER),'\Cmc_ZE.png'))
    saveas(figure(2),append(append('Different Sources Cmc\',STR_ITER),'\Cmc_FR_Mouth_Propagated.png'))
    saveas(figure(3),append(append('Different Sources Cmc\',STR_ITER),'\Cmc_Electrical_Variables.png'))
    saveas(figure(4),append(append('Different Sources Cmc\',STR_ITER),'\Cmc_Eff.png'))
    saveas(figure(5),append(append('Different Sources Cmc\',STR_ITER),'\Cmc_ParticleVelocity_And_Displacement.png')) 
    
elseif TS_VAR == 7
    
    writematrix([TS;string([Bl Re Mms Cmc Fs Cmc Rmc])],append(append('Different Sources Rmc\',STR_ITER),'\Thiele_Small_Parameters.xlsx'))

    saveas(figure(1),append(append('Different Sources Rmc\',STR_ITER),'\Rmc_ZE.png'))
    saveas(figure(2),append(append('Different Sources Rmc\',STR_ITER),'\Rmc_FR_Mouth_Propagated.png'))
    saveas(figure(3),append(append('Different Sources Rmc\',STR_ITER),'\Rmc_Electrical_Variables.png'))
    saveas(figure(4),append(append('Different Sources Rmc\',STR_ITER),'\Rmc_Eff.png'))
    saveas(figure(5),append(append('Different Sources Rmc\',STR_ITER),'\Rmc_ParticleVelocity_And_Displacement.png')) 
    
else
    
    disp('   NO SE GUARDARA NADA   ')
    
end
    
    
end

