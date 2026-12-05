function [] = PLT2(ITER,TS_VAR,f,N,NN,THETA,theta,P,Source_Radiation_dB_T,DI,DI_NSRC,Frequency_Response...
    ,Phase_Frequency_Response,Frequency_Response_NSRC,OCT_dB,P_OCT_NSRC_dB,dist_src,theta_idx,OCTAVAS)

close all;
STR_ITER = num2str(ITER);

Xplot=100;
Yplot=70;
width=1200;
height=600;


figure(2)
semilogx(f,DI(:,:))
hold on
% semilogx(f,DI_NSRC,'--','LineWidth',2)
title({'Directivity Index of Array Sources'...
        ,['Distance Between Sources = ', num2str(dist_src),'m']...
        ,['r = 1','m']...
        ,[' \theta = ',num2str(theta(theta_idx),2),'°']}...
        ,'FontName','Times New Roman','FontSize', 13)
xlabel('Frequency [Hz]','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('DI','Fontname','Times','FontSize', 13,'fontweight','bold')
ldg = legend(string(NN),'NumColumns',2,'Location','northwest');
title(ldg,'Source')
grid on,axis tight
ylim([min(min(DI(:,:)))-1 max(max(DI(:,:)))+1])
hold off

set(gcf,'position',[Xplot,Yplot,width,height])

figure(3)
subplot 311
% semilogx(f,Frequency_Response(1,:),'k--','LineWidth',1.3)
% hold on
semilogx(f,Frequency_Response(:,:),'LineWidth',1.1)
% semilogx(f,Frequency_Response_NSRC,'--','LineWidth',2)
xline(100,'k--','LineWidth',1.2);
xline(20000,'k--','LineWidth',1.2);
title({'Frequency Response of Array Sources'...
        ,['Distance Between Sources = ', num2str(dist_src),'m'...
        ,' , ','r = 1','m'...
        ,' , ',' \theta = ',num2str(theta(theta_idx),2),'°']}...
        ,'FontName','Times New Roman','FontSize', 13)
% xlabel('Frequency[Hz]','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('SPL [dB]','Fontname','Times','FontSize', 13,'fontweight','bold')
ldg = legend(string(NN),'NumColumns',2,'Location','northwest');
title(ldg,'Source')
grid on, axis tight
ylim([min(min(Frequency_Response(:,:)))-3 max(max(Frequency_Response(:,:)))+3])
hold off

subplot 312
% semilogx(f,Phase_Frequency_Response(1,:),'k--','LineWidth',1.3)
% hold on
semilogx(f,Phase_Frequency_Response(:,:),'LineWidth',1.1)
xlabel('Frequency [Hz]','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Phase [Deg]','Fontname','Times','FontSize', 13,'fontweight','bold')
ldg = legend(string(NN),'NumColumns',2,'Location','northwest');
title(ldg,'Source')
grid on, axis tight

subplot 313
% semilogx(f,Phase_Frequency_Response(round(N/2),:)-Phase_Frequency_Response(round(N/2),:),'k--','LineWidth',1.5)
hold on
semilogx(f,Phase_Frequency_Response(round(N/2),:)-Phase_Frequency_Response(:,:),'LineWidth',1.1)
xlabel('Frequency [Hz]','Fontname','Times','FontSize', 13,'fontweight','bold')
ylabel('Phase  Difference [Deg]','Fontname','Times','FontSize', 13,'fontweight','bold')
ldg = legend(string(NN),'NumColumns',2,'Location','northwest');
title(ldg,'Source')
grid on, axis tight
set(gcf,'position',[Xplot-95,Yplot-50,width+200,height+60])
% set(gcf,'position',[Xplot,Yplot,width,height])


figure(4)
bar(OCT_dB)
title({'Sound Pressure Level Spectrum in Octaves '...
    ,['Distance Between Sources = ', num2str(dist_src),'m']...
    ,['r  = 1','m']...
    ,[' \theta = ',num2str(theta(theta_idx),2),'°']}...
    ,'FontName','Times New Roman','FontSize', 13)
xlabel('Octaves [Hz]','FontName','Times New Roman','FontSize', 12,'fontweight','bold')
ylabel('SPL [dB]','FontName','Times New Roman','FontSize', 11,'fontweight','bold')
xticks(1:length(OCTAVAS))
xticklabels(num2str(OCTAVAS'))
ldg = legend([string(NN) 'Array'],'NumColumns',2,'Location','northwest');
title(ldg,'Source')
grid on
set(gcf,'position',[Xplot,Yplot,width,height])

figure(5)
ax = polaraxes;
polarplot(mean(THETA,1),P_OCT_NSRC_dB(:,:))
ax.ThetaZeroLocation = 'top';
thetalim(rad2deg([theta(end) theta(1)]))
title({'Array Directivity pattern in Octaves',...
[' N = ', num2str(N),...
' , ',...
'r  = 1','m',...
' , ',...
'Distance Between Sources = ', num2str(dist_src),'m']})
 ldg = legend(num2str(OCTAVAS',5),'NumColumns',1);
title(ldg,'Octaves')
set(gcf,'position',[Xplot,Yplot,width,height])
thetaticks(180:10:-180)
rticks(0:10:max(max(P_OCT_NSRC_dB(:,:)))+10)
thetaticks(-180:10:180)
set(gcf,'position',[Xplot,Yplot,width,height])

figure(6)
% subplot(121)
% contourf((mean(THETA,1)*180)./pi,f,abs(P))
% title({'Pressure Magnitude'...
%     ,['Distance Between Sources = ', num2str(dist_src),'m']...
%     ,['r = 1','m']}...
%     ,'FontName','Times New Roman','FontSize', 13)
% shading interp;
% ylabel('Frequency[Hz]','Fontname','Times','FontSize', 13,'fontweight','bold')
% xlabel('Angle [Deg]','Fontname','Times','FontSize', 13,'fontweight','bold')
% % caxis([min(min(abs(P))) max(max(abs(P)))])
% caxis([2e-6 2])
% colormap jet; colorbar

% subplot(122)
hold on
contourf((mean(THETA,1)*180)./pi,f,Source_Radiation_dB_T)
yline(366,'k--','LineWidth',2);
yline(3865,'k--','LineWidth',2);
title({'Directivity Pattern'...
    ,['Distance Between Sources = ', num2str(dist_src),'m']...
    ,['r = 1','m']}...
    ,'FontName','Times New Roman','FontSize', 13)
ylabel('Frequency [Hz]','Fontname','Times','FontSize', 13,'fontweight','bold')
xlabel('Angle [Deg]','Fontname','Times','FontSize', 13,'fontweight','bold')
shading interp;
% caxis([min(min(Source_Radiation_dB_T)) max(max(Source_Radiation_dB_T))])
caxis([30 103])
colormap jet; colorbar
set(gca, 'YScale', 'log')
set(gcf,'position',[Xplot+150,Yplot-30,width-300,height+55])

if TS_VAR == 1
        
%     saveas(figure(1),append(append('Equal Sources\',STR_ITER),'\Directivity_plot.png'))
    saveas(figure(2),append(append('Equal Sources\',STR_ITER),'\Ref_Directivity_Index.png'))
    saveas(figure(3),append(append('Equal Sources\',STR_ITER),'\Ref_Frequency_Response.png'))
    saveas(figure(4),append(append('Equal Sources\',STR_ITER),'\Ref_Sound_Level_Pressure_Spectrum_in_Octaves.png'))
    saveas(figure(5),append(append('Equal Sources\',STR_ITER),'\Ref_Directivity_pattern_in_octaves_Sources_Sythesis.png'))
    saveas(figure(6),append(append('Equal Sources\',STR_ITER),'\Ref_Contourf_Directivity_Pattern.png'))
    
elseif TS_VAR == 2
    
%     saveas(figure(1),append(append('Different Sources ALL\',STR_ITER),'\Directivity_plot.png'))
    saveas(figure(2),append(append('Different Sources ALL\',STR_ITER),'\All_Directivity_Index.png'))
    saveas(figure(3),append(append('Different Sources ALL\',STR_ITER),'\All_Frequency_Response.png'))
    saveas(figure(4),append(append('Different Sources ALL\',STR_ITER),'\All_Sound_Level_Pressure_Spectrum_in_Octaves.png'))
    saveas(figure(5),append(append('Different Sources ALL\',STR_ITER),'\All_Directivity_pattern_in_octaves_Sources_Sythesis.png'))
    saveas(figure(6),append(append('Different Sources ALL\',STR_ITER),'\All_Contourf_Directivity_Pattern.png'))
    
    
elseif TS_VAR == 3
    
%     saveas(figure(1),append(append('Different Sources Bl\',STR_ITER),'\Directivity_plot.png'))
    saveas(figure(2),append(append('Different Sources Bl\',STR_ITER),'\Bl_Directivity_Index.png'))
    saveas(figure(3),append(append('Different Sources Bl\',STR_ITER),'\Bl_Frequency_Response.png'))
    saveas(figure(4),append(append('Different Sources Bl\',STR_ITER),'\Bl_Sound_Level_Pressure_Spectrum_in_Octaves.png'))
    saveas(figure(5),append(append('Different Sources Bl\',STR_ITER),'\Bl_Directivity_pattern_in_octaves_Sources_Sythesis.png'))
    saveas(figure(6),append(append('Different Sources Bl\',STR_ITER),'\Bl_Contourf_Directivity_Pattern.png'))
    
elseif TS_VAR == 4
    
%     saveas(figure(1),append(append('Different Sources Re\',STR_ITER),'\Directivity_plot.png'))
    saveas(figure(2),append(append('Different Sources Re\',STR_ITER),'\Re_Directivity_Index.png'))
    saveas(figure(3),append(append('Different Sources Re\',STR_ITER),'\Re_Frequency_Response.png'))
    saveas(figure(4),append(append('Different Sources Re\',STR_ITER),'\Re_Sound_Level_Pressure_Spectrum_in_Octaves.png'))
    saveas(figure(5),append(append('Different Sources Re\',STR_ITER),'\Re_Directivity_pattern_in_octaves_Sources_Sythesis.png'))
    saveas(figure(6),append(append('Different Sources Re\',STR_ITER),'\Re_Contourf_Directivity_Pattern.png')) 
    
elseif TS_VAR == 5
    
%     saveas(figure(1),append(append('Different Sources Mms\',STR_ITER),'\Directivity_plot.png'))
    saveas(figure(2),append(append('Different Sources Mms\',STR_ITER),'\Mmd_Directivity_Index.png'))
    saveas(figure(3),append(append('Different Sources Mms\',STR_ITER),'\Mmd_Frequency_Response.png'))
    saveas(figure(4),append(append('Different Sources Mms\',STR_ITER),'\Mmd_Sound_Level_Pressure_Spectrum_in_Octaves.png'))
    saveas(figure(5),append(append('Different Sources Mms\',STR_ITER),'\Mmd_Directivity_pattern_in_octaves_Sources_Sythesis.png'))
    saveas(figure(6),append(append('Different Sources Mms\',STR_ITER),'\Mmd_Contourf_Directivity_Pattern.png')) 
    

elseif TS_VAR == 6
    
%     saveas(figure(1),append(append('Different Sources Cmc\',STR_ITER),'Directivity_plot.png'))
    saveas(figure(2),append(append('Different Sources Cmc\',STR_ITER),'\Cmc_Directivity_Index.png'))
    saveas(figure(3),append(append('Different Sources Cmc\',STR_ITER),'\Cmc_Frequency_Response.png'))
    saveas(figure(4),append(append('Different Sources Cmc\',STR_ITER),'\Cmc_Sound_Level_Pressure_Spectrum_in_Octaves.png'))
    saveas(figure(5),append(append('Different Sources Cmc\',STR_ITER),'\Cmc_Directivity_pattern_in_octaves_Sources_Sythesis.png'))
    saveas(figure(6),append(append('Different Sources Cmc\',STR_ITER),'\Cmc_Contourf_Directivity_Pattern.png')) 
    

elseif TS_VAR == 7
    
%     saveas(figure(1),append(append('Different Sources Rmc\',STR_ITER),'\Directivity_plot.png'))
    saveas(figure(2),append(append('Different Sources Rmc\',STR_ITER),'\Rmc_Directivity_Index.png'))
    saveas(figure(3),append(append('Different Sources Rmc\',STR_ITER),'\Rmc_Frequency_Response.png'))
    saveas(figure(4),append(append('Different Sources Rmc\',STR_ITER),'\Rmc_Sound_Level_Pressure_Spectrum_in_Octaves.png'))
    saveas(figure(5),append(append('Different Sources Rmc\',STR_ITER),'\Rmc_Directivity_pattern_in_octaves_Sources_Sythesis.png'))
    saveas(figure(6),append(append('Different Sources Rmc\',STR_ITER),'\Rmc_Contourf_Directivity_Pattern.png')) 
    
else
    
    disp('   NO SE GUARDARA NADA   ')
    
end

end

