function [] = DirectivityPattern_Comparison(f_disp,FIDX,NumIter,All_directivity)

close all;

NUMITER = 1:NumIter;

Xplot=100;
Yplot=70;
width=1200;
height=600;

TS = {'Ideal Sources','All its Thiele Small Differents','Different Bl','Different Re','Different Mmd','Different Cmc','Different Rmc'};
pcont=0;
for ITER = 1:NumIter
    for TS_VAR = 1:7
        for Fdisp = 1:length(f_disp)
    
                
            
                EMC_DP(ITER,Fdisp,TS_VAR)= sqrt(immse( All_directivity(FIDX(Fdisp),:,1),All_directivity(FIDX(Fdisp),:,pcont+1)));
                CORR_DP(ITER,Fdisp,TS_VAR) = corr2(All_directivity(FIDX(Fdisp),:,1),All_directivity(FIDX(Fdisp),:,pcont+1));

                
        end
             pcont=pcont+1;
    end
end


for TS_VAR = 1:7
   
                 
    figure(TS_VAR)
    
    subplot(211)     
    semilogx(f_disp,EMC_DP(:,:,TS_VAR),'LineWidth',1.2)
    axis tight, grid on,grid minor
    title({'Statistics Metrics',append('Directivity Plot of Arrays with ',string(TS(TS_VAR)))} ...
    ,'FontName','Times New Roman','FontSize', 13)
%     xlabel('Frequency [Hz]','Fontname','Times','FontSize', 12,'fontweight','bold')    
    ylabel('Root Mean Square Error [dB]','Fontname','Times','FontSize', 12,'fontweight','bold')
    ldg = legend(string(NUMITER),'NumColumns',1,'Location','northwest');
    title(ldg,'Array')
    set(gcf,'position',[Xplot,Yplot,width,height]) 
    
    subplot(212)     
    semilogx(f_disp,CORR_DP(:,:,TS_VAR),'LineWidth',1.2)
    axis tight, grid on,grid minor
%     title({'Correlation',append('Directivity Plot of Arrays with ',string(TS(TS_VAR)))}...
%     ,'FontName','Times New Roman','FontSize', 13)
    xlabel('Frequency [Hz]','Fontname','Times','FontSize', 12,'fontweight','bold')    
    ylabel('Correlation','Fontname','Times','FontSize', 12,'fontweight','bold')
    ldg = legend(string(NUMITER),'NumColumns',1,'Location','northwest');
    title(ldg,'Array')
    set(gcf,'position',[Xplot,Yplot,width,height])
            
    if TS_VAR == 1
     saveas(figure(TS_VAR),append(append('Differences Directivity Plot\Ref_DP_MSECORR.png')))

    
    elseif TS_VAR == 2
    
     saveas(figure(TS_VAR),append(append('Differences Directivity Plot\All_DP_MSECORR.png')))

    
    elseif TS_VAR == 3  
    
      saveas(figure(TS_VAR),append(append('Differences Directivity Plot\Bl_DP_MSECORR.png')))
  
    elseif TS_VAR == 4
    
  saveas(figure(TS_VAR),append(append('Differences Directivity Plot\Re_DP_MSECORR.png')))
    
    elseif TS_VAR == 5
    
  saveas(figure(TS_VAR),append(append('Differences Directivity Plot\Mmd_DP_MSECORR.png')))

    elseif TS_VAR == 6
    
  saveas(figure(TS_VAR),append(append('Differences Directivity Plot\Cmc_DP_MSECORR.png')))

    elseif TS_VAR == 7
    
  saveas(figure(TS_VAR),append(append('Differences Directivity Plot\Rmc_DP_MSECORR.png')))
    else
    
    disp('   NO SE GUARDARA NADA   ')
    
    end
    
end


end
