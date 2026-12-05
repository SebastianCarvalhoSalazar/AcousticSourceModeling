function [] = DirectivityIndexComparison(f,NumIter,All_DI_NSRC,dist_src)
clc;
NUMITER = 1:NumIter;
close all;
Xplot=100;
Yplot=70;
width=1200;
height=600;

% Differences_DI = zeros(NumIter,length(f),8);
All_DI_NSRC1 = zeros(NumIter,length(f),8);
EMC_DI = zeros(7,NumIter);
TS = {'Equal Thiele Small','All its Thiele Small Differents','Different Bl','Different Re','Different Mmd','Different Cmc','Different Rmc'};

for ITER = 1:NumIter
    for TS_VAR = 1:7
%         Differences_DI(ITER,:,TS_VAR) = (All_DI_NSRC(1,:,1)-All_DI_NSRC(TS_VAR,:,ITER));
        EMC_DI(TS_VAR,ITER) = sqrt(immse(All_DI_NSRC(1,:,1),All_DI_NSRC(TS_VAR,:,ITER)));
        All_DI_NSRC1(ITER,:,TS_VAR) = All_DI_NSRC(TS_VAR,:,ITER);
    end
end

for PLT = 1:7
    
    figure(PLT)
    semilogx(f,All_DI_NSRC(1,:,1),'k--','LineWidth',2) 
    hold on
    semilogx(f,All_DI_NSRC1(:,:,PLT),'LineWidth',1)
    xline(366,'k--','LineWidth',1.2);
    xline(3865,'k--','LineWidth',1.2);
    txt = ['RMSE: ' ; string(round(EMC_DI(PLT,:),6))'];
    text(25,2.5,txt)
    axis tight, grid on,grid minor
    
    title({'Directivity Index' ; append('Arrays with ',string(TS(PLT)));...
        ['Distance Between Sources = ', num2str(dist_src),'m'];'r = 1m'}...
    ,'FontName','Times New Roman','FontSize', 13)

    xlabel('Frequency [Hz]','Fontname','Times','FontSize', 12,'fontweight','bold')    
    ylabel('DI','Fontname','Times','FontSize', 12,'fontweight','bold')
    ldg = legend(['Reference' string(NUMITER)],'NumColumns',1,'Location','northwest');
    title(ldg,'Array')
    ylim([min(All_DI_NSRC(1,:,1))-1 max(All_DI_NSRC(1,:,1))+1])
    set(gcf,'position',[Xplot,Yplot,width,height])
    
    
    if PLT == 1

        saveas(figure(PLT),'Differences Directivity Index\Ref_D_DI.png')


    elseif PLT == 2

           saveas(figure(PLT),'Differences Directivity Index\All_D_DI.png')


    elseif PLT == 3

          saveas(figure(PLT),'Differences Directivity Index\Bl_D_DI.png')
          
    elseif PLT == 4

          saveas(figure(PLT),'Differences Directivity Index\Re_D_DI.png')

    elseif PLT == 5

           saveas(figure(PLT),'Differences Directivity Index\Mmd_D_DI.png')

    elseif PLT == 6

           saveas(figure(PLT),'Differences Directivity Index\Cmc_D_DI.png')


    elseif PLT == 7

           saveas(figure(PLT),'Differences Directivity Index\Rmc_D_DI.png')
    else

        disp('   NO SE GUARDARA NADA   ')

    end
    
end

end

