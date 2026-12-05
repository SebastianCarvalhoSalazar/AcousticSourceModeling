function [] = PLT2_1(ITER, TS_VAR,f,dist_src,N,THETA,theta,P_OCT_NSRC_dB,Source_Radiation_dB_T,FIDX)
close all;
STR_ITER = num2str(ITER);
Xplot=100;
Yplot=70;
width=1200;
height=600;

for F = 1:length(FIDX)

    figure(F) 
    ax = polaraxes;
    hold on
    polarplot(mean(THETA),Source_Radiation_dB_T(FIDX(F),:),'k','LineWidth',1.2)
    ax.ThetaZeroLocation = 'top';
    thetalim(rad2deg([theta(end) theta(1)]))
    title({'Directivity Pattern',...
        [' f = ',num2str(f(FIDX(F))),'Hz',...
        ' , ',...
        ' N = ', num2str(N),...
        ' , ',...
        'r  = 1','m',...
        ' , ',...
        'Distance Between Sources = ', num2str(dist_src),'m']})
    thetaticks(-180:10:180)
    rticks(0:10:max(max(P_OCT_NSRC_dB(:,:)))+10)
    set(gcf,'position',[Xplot,Yplot,width,height])
    
    if TS_VAR == 1

        saveas(figure(F),append(append('Equal Sources\',STR_ITER,'\Ref_Directivity_Pattern_',num2str(f(FIDX(F)))),'Hz.png'))


    elseif TS_VAR == 2

        saveas(figure(F),append(append('Different Sources ALL\',STR_ITER,'\All_Directivity_Pattern_',num2str(f(FIDX(F)))),'Hz.png'))


    elseif TS_VAR == 3

        saveas(figure(F),append(append('Different Sources Bl\',STR_ITER,'\Bl_Directivity_Pattern_',num2str(f(FIDX(F)))),'Hz.png'))


    elseif TS_VAR == 4

        saveas(figure(F),append(append('Different Sources Re\',STR_ITER,'\Re_Directivity_Pattern_',num2str(f(FIDX(F)))),'Hz.png'))


    elseif TS_VAR == 5

        saveas(figure(F),append(append('Different Sources Mms\',STR_ITER,'\Mmd_Directivity_Pattern_',num2str(f(FIDX(F)))),'Hz.png'))


    elseif TS_VAR == 6

        saveas(figure(F),append(append('Different Sources Cmc\',STR_ITER,'\Cmc_Directivity_Pattern_',num2str(f(FIDX(F)))),'Hz.png'))


    elseif TS_VAR == 7

        saveas(figure(F),append(append('Different Sources Rmc\',STR_ITER,'\Rmc_Directivity_Pattern_',num2str(f(FIDX(F)))),'Hz.png'))

    else

        disp('   NO SE GUARDARA NADA   ')

    end

end
end

