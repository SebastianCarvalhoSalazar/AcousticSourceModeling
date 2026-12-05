function [] = SrcSynthesisComparison(N,Sdb,f_disp,FIDX,f,X,Y,ka,src,THETA,kd,NumIter,AllN_Sourses_Radiation_dB,All_Source_Radiation,dist_src)

close all;

NUMITER = 1:NumIter;

Xplot=5;
Yplot=20;
width=1400;
height=660;
a1 = sqrt(Sdb/pi);
res = 0.05;

TS = {'Ideal Sources','All its Thiele Small Differents','Different Bl','Different Re','Different Mmd','Different Cmc','Different Rmc'};
TSS = {'All','Bl','Re','Mmd','Cmc','Rmc'};
pcont=1;
cont=0;
for ITER = 1:NumIter
    for TS_VAR = 1:7
        for Fdisp = 1:length(f_disp)
            
            Differences_N_Sources_Radiation_dB(:,:,1+cont) = AllN_Sourses_Radiation_dB(:,:,Fdisp)-AllN_Sourses_Radiation_dB(:,:,1+cont);
            
            r1 = ((a1^2)*f_disp(Fdisp)/344)-(344/(4*f_disp(Fdisp)));
            if r1>0
                
                r1r = floor(r1)+ceil( (r1-floor(r1))/res) * res;   
                EMC_SrcsSynthesys(1+cont)= immse( AllN_Sourses_Radiation_dB(1:121-(r1r/res),:,Fdisp),AllN_Sourses_Radiation_dB(1:121-(r1r/res),:,1+cont));
                CORR(1+cont) = corr2(AllN_Sourses_Radiation_dB(1:121-(r1r/res),:,Fdisp),AllN_Sourses_Radiation_dB(1:121-(r1r/res),:,1+cont));
                
            else
            
                EMC_SrcsSynthesys(1+cont)=immse( AllN_Sourses_Radiation_dB(:,:,Fdisp),AllN_Sourses_Radiation_dB(:,:,1+cont));
                CORR(1+cont) = corr2(AllN_Sourses_Radiation_dB(:,:,Fdisp),AllN_Sourses_Radiation_dB(:,:,1+cont));

                
            end
             cont=cont+1;

        end 
        
         if TS_VAR ==1
         EMCTS(ITER,:,TS_VAR) =  EMC_SrcsSynthesys(cont-(length(f_disp)-1):cont);
         CORR_TS(ITER,:,TS_VAR) = CORR(cont-(length(f_disp)-1):cont);      
        elseif TS_VAR == 2
         EMCTS(ITER,:,TS_VAR) =  EMC_SrcsSynthesys(cont-(length(f_disp)-1):cont);
         CORR_TS(ITER,:,TS_VAR) = CORR(cont-(length(f_disp)-1):cont);
        elseif TS_VAR == 3
         EMCTS(ITER,:,TS_VAR)= EMC_SrcsSynthesys(cont-(length(f_disp)-1):cont);
         CORR_TS(ITER,:,TS_VAR) = CORR(cont-(length(f_disp)-1):cont);
        elseif TS_VAR == 4
         EMCTS(ITER,:,TS_VAR)= EMC_SrcsSynthesys(cont-(length(f_disp)-1):cont);
         CORR_TS(ITER,:,TS_VAR) = CORR(cont-(length(f_disp)-1):cont);
        elseif TS_VAR == 5
         EMCTS(ITER,:,TS_VAR)= EMC_SrcsSynthesys(cont-(length(f_disp)-1):cont);
         CORR_TS(ITER,:,TS_VAR) = CORR(cont-(length(f_disp)-1):cont);
        elseif TS_VAR == 6
         EMCTS(ITER,:,TS_VAR)= EMC_SrcsSynthesys(cont-(length(f_disp)-1):cont);
         CORR_TS(ITER,:,TS_VAR) = CORR(cont-(length(f_disp)-1):cont);
         elseif TS_VAR == 7
         EMCTS(ITER,:,TS_VAR)= EMC_SrcsSynthesys(cont-(length(f_disp)-1):cont);
         CORR_TS(ITER,:,TS_VAR) = CORR(cont-(length(f_disp)-1):cont);
         end
%             Differences_N_Sources_Radiation(:,:,pcont)=abs(All_Source_Radiation(:,:,1)- All_Source_Radiation(:,:,pcont));
            EMC_N_Sources(pcont)= immse(All_Source_Radiation(:,:,1), All_Source_Radiation(:,:,pcont));
            CORR_N_Sources(pcont)= corr2(All_Source_Radiation(:,:,1), All_Source_Radiation(:,:,pcont));
            pcont = pcont+1;
            
    end
end
%%
cont=0;
for ITER = 1:NumIter
    STR_ITER = num2str(ITER);
    for TS_VAR = 1:7
        for Fdisp = 1:length(f_disp)
            
    figure(Fdisp)
    pcolor(X,Y,Differences_N_Sources_Radiation_dB(:,:,(1+cont)))
    title({'Synthesized SPL Field','Difference Between Ideal and Non Ideal Array',['ka = ' num2str(ka(1,FIDX(Fdisp))')...
        ,' , ','kd = ',num2str(kd(1,FIDX(Fdisp))') ...
        ,' , ','f = ',num2str(f(FIDX(Fdisp))),'Hz'],['MSE = ',num2str(round(EMC_SrcsSynthesys(cont+1),3)),' dB SPL']},'FontSize',15);
%     axis equal; 
    caxis([0 10])
    shading interp; colorbar; set(gca, 'FontSize',21);
    xlabel('X (m)','FontSize',24); ylabel('Y (m)','FontSize',24)
    xlim([X(1,1), X(end,end)]); ylim([Y(end,end), Y(1,1)])
    hold on;
    plot(src(:,1),src(:,2),'md')
    colormap jet
    set(gcf,'position',[Xplot,Yplot,width,height])    
            
    if TS_VAR == 1
    saveas(figure(Fdisp),append(append('Equal Sources\',STR_ITER,'\Ref_D_SPLField',num2str(f(FIDX(Fdisp)))),'Hz.png'))

    
    elseif TS_VAR == 2
    
    saveas(figure(Fdisp),append(append('Different Sources ALL\',STR_ITER,'\All_D_SPLField',num2str(f(FIDX(Fdisp)))),'Hz.png'))

    
    elseif TS_VAR == 3  
    
    saveas(figure(Fdisp),append(append('Different Sources Bl\',STR_ITER,'\Bl_D_SPLField',num2str(f(FIDX(Fdisp)))),'Hz.png'))

  
    elseif TS_VAR == 4
    
    saveas(figure(Fdisp),append(append('Different Sources Re\',STR_ITER,'\Re_D_SPLField',num2str(f(FIDX(Fdisp)))),'Hz.png'))

    
    elseif TS_VAR == 5
    
    saveas(figure(Fdisp),append(append('Different Sources Mms\',STR_ITER,'\Mmd_D_SPLField',num2str(f(FIDX(Fdisp)))),'Hz.png'))


    elseif TS_VAR == 6
    
    saveas(figure(Fdisp),append(append('Different Sources Cmc\',STR_ITER,'\Cmc_D_SPLField',num2str(f(FIDX(Fdisp)))),'Hz.png'))


    elseif TS_VAR == 7
    
    saveas(figure(Fdisp),append(append('Different Sources Rmc\',STR_ITER,'\Rmc_D_SPLField',num2str(f(FIDX(Fdisp)))),'Hz.png'))

    else
    
    disp('   NO SE GUARDARA NADA   ')
    
    end
    
     cont=cont+1;
    
        end
    end
end
close all

for TS_VAR = 1:7       
    
    figure(TS_VAR)
    
    subplot(211)     
    semilogx(f_disp,sqrt(EMCTS(:,:,TS_VAR)),'LineWidth',1.2)
    axis tight, grid on,grid minor
    title({'Statistics Metrics',append('Arrays with ',string(TS(TS_VAR)))} ...
    ,'FontName','Times New Roman','FontSize', 13)
%     xlabel('Frequency [Hz]','Fontname','Times','FontSize', 12,'fontweight','bold')    
    ylabel('Root Mean Square Error [dB]','Fontname','Times','FontSize', 12,'fontweight','bold')
    ldg = legend(string(NUMITER),'NumColumns',1,'Location','northwest');
    title(ldg,'Array')
    set(gcf,'position',[Xplot,Yplot,width,height])
%     ylim([0.5 1.1])   
    
    subplot(212)     
    semilogx(f_disp,CORR_TS(:,:,TS_VAR),'LineWidth',1.2)
    axis tight, grid on,grid minor
%     title({'Correlation Index',append('Arrays with ',string(TS(TS_VAR)))}...
%     ,'FontName','Times New Roman','FontSize', 13)
    xlabel('Frequency [Hz]','Fontname','Times','FontSize', 12,'fontweight','bold')    
    ylabel('Correlation','Fontname','Times','FontSize', 12,'fontweight','bold')
    ldg = legend(string(NUMITER),'NumColumns',1,'Location','northwest');
    title(ldg,'Array')
    set(gcf,'position',[Xplot,Yplot,width,height])
%     ylim([ 1.1])   
            
    if TS_VAR == 1
     
        saveas(figure(TS_VAR),append(append('Differences Synthesized Field\Ref_MSECORR_SPLField.png')))
    
    elseif TS_VAR == 2
    
        saveas(figure(TS_VAR),append(append('Differences Synthesized Field\All_MSECORR_SPLField.png')))

    
    elseif TS_VAR == 3  
    
        saveas(figure(TS_VAR),append(append('Differences Synthesized Field\Bl_MSECORR_SPL_Field.png')))
  
    elseif TS_VAR == 4
    
        saveas(figure(TS_VAR),append(append('Differences Synthesized Field\Re_MSECORR_SPLField.png')))
    
    elseif TS_VAR == 5
    
        saveas(figure(TS_VAR),append(append('Differences Synthesized Field\Mmd_MSECORR_SPLField.png')))

    elseif TS_VAR == 6
    
        saveas(figure(TS_VAR),append(append('Differences Synthesized Field\Cmc_MSECORR_SPLField.png')))

    elseif TS_VAR == 7
    
        saveas(figure(TS_VAR),append(append('Differences Synthesized Field\Rmc_MSECORR_SPLField.png')))
    else
    
        disp('   NO SE GUARDARA NADA   ')
    
    end
    
     cont=cont+1;
    
end
close all

EMC_N_Sourcess = reshape(EMC_N_Sources,[7,NumIter])';
CORR_N_Sourcess = reshape(CORR_N_Sources,[7,NumIter])';

figure(1)
subplot(211)
plot(1:NumIter,sqrt(EMC_N_Sourcess(:,2:end)),'LineWidth',1.2)
title({'Statistics Metrics' ; 'Directivity Pattern'}...
    ,'FontName','Times New Roman','FontSize', 13)
ylabel('Root Mean Square Error','Fontname','Times','FontSize', 13,'fontweight','bold')
% xlabel('Array','Fontname','Times','FontSize', 13,'fontweight','bold')
grid on,grid minor,axis tight
ldg = legend(TSS','NumColumns',2,'Location','northwest');
title(ldg,'Parameter')
xticks(1:N)
xticklabels(num2str((1:N)'))
set(gcf,'position',[Xplot,Yplot,width,height])   
ylim([min(min(sqrt(EMC_N_Sourcess(:,2:end))))-1 max(max(sqrt(EMC_N_Sourcess(:,2:end))))+1])

subplot(212)
plot(1:NumIter,CORR_N_Sourcess(:,2:end),'LineWidth',1.2)
% title({'Correlation Index' ; 'Sound Pressure Level'}...
%     ,'FontName','Times New Roman','FontSize', 13)
ylabel('Correlation Index','Fontname','Times','FontSize', 13,'fontweight','bold')
xlabel('Array','Fontname','Times','FontSize', 13,'fontweight','bold')
grid on,grid minor,axis tight
ldg = legend(TSS','NumColumns',2,'Location','southwest');
title(ldg,'Parameter')
xticks(1:N)
xticklabels(num2str((1:N)'))
set(gcf,'position',[Xplot,Yplot,width,height])   
ylim([min(min(CORR_N_Sourcess(:,2:end))) 1.002])

saveas(figure(1),'Differences Synthesized Field\MSECORR_P_Matrix.png')



end
