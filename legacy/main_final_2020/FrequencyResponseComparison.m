function [] = FrequencyResponseComparison(f,NumIter,AllFrequencyResponsesTs,dist_src)

NUMITER = 1:NumIter;
close all;
Xplot=100;
Yplot=70;
width=1200;
height=600;

% Differences_FR = zeros(NumIter,length(f),8);
AllFrequencyResponsesTs1 = zeros(NumIter,length(f),8);
EMC_FR = zeros(7,NumIter);
TS = {'Equal Thiele Small','All its Thiele Small Differents','Different Bl','Different Re','Different Mmd','Different Cmc','Different Rmc'};

for ITER = 1:NumIter
    for TS_VAR = 1:7
%         Differences_FR(ITER,:,TS_VAR) = (AllFrequencyResponsesTs(1,:,1)-AllFrequencyResponsesTs(TS_VAR,:,ITER));
        EMC_FR(TS_VAR,ITER) = sqrt(immse(AllFrequencyResponsesTs(1,:,1),AllFrequencyResponsesTs(TS_VAR,:,ITER)));
        AllFrequencyResponsesTs1(ITER,:,TS_VAR) = AllFrequencyResponsesTs(TS_VAR,:,ITER);
    end
end

for PLT = 1:7
    
    figure(PLT)
    semilogx(f,AllFrequencyResponsesTs(1,:,1),'k--','LineWidth',2) 
    hold on
    semilogx(f,AllFrequencyResponsesTs1(:,:,PLT),'LineWidth',1)
    xline(366,'k--','LineWidth',1.2);
    xline(3865,'k--','LineWidth',1.2);
    txt = ['RMSE: ' ; string(round(EMC_FR(PLT,:),6))'];
    text(25,98,txt)   % con linea
%     text(25,93,txt) % sin linea
    axis tight, grid on,grid minor
    
    title({'Frequency Response'; append('Arrays with ',string(TS(PLT)));...
        ['Distance Between Sources = ', num2str(dist_src),'m'];'r = 1m'}...
    ,'FontName','Times New Roman','FontSize', 13)

    xlabel('Frequency [Hz]','Fontname','Times','FontSize', 12,'fontweight','bold')    
    ylabel('SPL [dB]','Fontname','Times','FontSize', 12,'fontweight','bold')
    ldg = legend(['Reference' string(NUMITER) ],'NumColumns',1,'Location','northwest');
    title(ldg,'Array')
    ylim([min(AllFrequencyResponsesTs(1,:,1))-1 max(AllFrequencyResponsesTs(1,:,1))+1])
    set(gcf,'position',[Xplot,Yplot,width,height])
    
    if PLT == 1

        saveas(figure(PLT),'Differences Frequency Response\Ref_DFR.png')


    elseif PLT == 2

           saveas(figure(PLT),'Differences Frequency Response\All_DFR.png')


    elseif PLT == 3

          saveas(figure(PLT),'Differences Frequency Response\Bl_DFR.png')
          
    elseif PLT == 4

          saveas(figure(PLT),'Differences Frequency Response\Re_DFR.png')

    elseif PLT == 5

           saveas(figure(PLT),'Differences Frequency Response\Mmd_DFR.png')

    elseif PLT == 6

           saveas(figure(PLT),'Differences Frequency Response\Cmc_DFR.png')


    elseif PLT == 7

           saveas(figure(PLT),'Differences Frequency Response\Rmc_DFR.png')
    else

        disp('   NO SE GUARDARA NADA   ')

    end
    
end

end

